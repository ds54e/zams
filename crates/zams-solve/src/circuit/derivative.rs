//! Exact transient forcing for derivatives of prescribed voltages.
use super::{Circuit, CircuitBuilder, Node, SmoothCurrent, Source, SourceLimit, GROUND};
use std::{collections::BTreeMap, sync::Arc};

// The waveform data is already bound by the source table. Keep the
// derivative wiring in stamp order, separate from the executable closures.
#[derive(Clone, Debug)]
pub(super) enum PrescribedRate {
    Voltage {
        p: Node,
        n: Node,
        order: usize,
    },
    Expression {
        device: usize,
        ports: Box<[(Node, Node)]>,
    },
}

impl CircuitBuilder {
    /// A time-only copy of a prescribed waveform has no source Jacobian.
    /// Keep the DAE equations for PAC and transient parameter adjoints, even
    /// when the nominal drive is DC and its time derivative vanishes.
    pub fn retain_source_derivatives(&mut self) {
        self.linearize_sources = true;
    }

    // Walk only independent KVL edges. A behavioral source's zero-volt
    // placeholder is not a short. Walking from p to n also handles floating
    // differential probes, reversed ammeters and stacked supplies.
    fn prescribed_path(&self, p: Node, n: Node) -> Option<Vec<(usize, f64)>> {
        let named: std::collections::BTreeSet<_> =
            self.named_sources.values().map(|s| s.index).collect();
        let mut edges = BTreeMap::<Node, Vec<_>>::new();
        for law in &self.kvl {
            let Some(i) = law.source else { continue };
            if law.control_term.is_some() || !named.contains(&i) {
                continue;
            }
            let (_, _, a, b, _) = self.linear_branches[law.voltage_term];
            edges.entry(a).or_default().push((b, i, 1.));
            edges.entry(b).or_default().push((a, i, -1.));
        }
        let mut queue = std::collections::VecDeque::from([p]);
        let mut parent = BTreeMap::new();
        while let Some(node) = queue.pop_front() {
            if node == n {
                let mut path = Vec::new();
                let mut at = n;
                while at != p {
                    let (prev, index, sign) = parent[&at];
                    path.push((index, sign));
                    at = prev;
                }
                return Some(path);
            }
            for &(next, index, sign) in edges.get(&node).into_iter().flatten() {
                if next != p && !parent.contains_key(&next) {
                    parent.insert(next, (node, index, sign));
                    queue.push_back(next);
                }
            }
        }
        None
    }

    fn register_rate_source(&mut self, index: usize) {
        match &self.sources[index].2 {
            Source::Pwl(points) => self.current_jumps.extend(points.iter().map(|p| p.0)),
            Source::Analytic(wave) => self.current_jumps.extend_from_slice(wave.breaks()),
            Source::Pulse(_) | Source::RepeatingPwl(_) => {
                self.periodic_current_jumps.insert(index);
            }
            Source::Dc(_) => (),
        }
    }

    fn stamp_rate(
        &mut self,
        binding: PrescribedRate,
        rate: impl Fn(f64, SourceLimit) -> (f64, Option<f64>) + Send + Sync + 'static,
    ) -> Node {
        // A derivative is zero at DC. At startup and subsequent corners,
        // project the outgoing value at fixed charge after the incoming solve.
        self.current_jumps.push(0.);
        let row = self.aux_unknown();
        self.stamp_vccs(row, GROUND, row, GROUND, 1.);
        let law = move |time, limit| match limit {
            SourceLimit::Dc => (0., Some(0.)),
            SourceLimit::Incoming { onset: Some(td), .. } if time >= td => {
                rate(td.next_down(), SourceLimit::Normal)
            }
            _ => rate(time, limit),
        };
        self.prescribed_rates.push(binding);
        self.smooth.push(SmoothCurrent(GROUND, row, Arc::new(law)));
        row
    }

    /// Stamp a prescribed voltage derivative, including higher sine derivatives.
    /// Return ground for a constant and None when the DAE must supply the rate.
    pub fn prescribed_voltage_derivative(
        &mut self,
        p: Node,
        n: Node,
        order: usize,
    ) -> Option<Node> {
        if self.linearize_sources || order == 0 {
            return None;
        }
        let path = self.prescribed_path(p, n)?;
        let mut terms = Vec::new();
        for &(index, sign) in &path {
            let mut wave = self.sources[index].2.clone();
            let curvature = match &mut wave {
                Source::Dc(_) => continue,
                Source::Analytic(sine) => {
                    for _ in 1..order {
                        *sine = sine.sine_derivative()?;
                    }
                    sine.sine_derivative().map(Source::Analytic)
                }
                _ if order == 1 => None,
                _ => return None,
            };
            terms.push((sign, wave, curvature));
        }
        if terms.is_empty() {
            return Some(GROUND);
        }
        for (index, _) in path {
            self.register_rate_source(index);
        }
        let binding = PrescribedRate::Voltage { p, n, order };
        Some(self.stamp_rate(binding, move |t, limit| {
            let mut rate = 0.;
            let mut slope = Some(0.);
            for (sign, wave, curvature) in &terms {
                let time = limit.pwl_sample(wave, t).map_or(t, |(time, _)| time);
                rate += sign * wave.slope(time);
                if let Some(c) = curvature {
                    slope = slope.map(|s| s + sign * c.slope(t));
                } else if matches!(wave, Source::Analytic(_)) {
                    slope = None;
                }
            }
            (rate, slope)
        }))
    }

    /// Supply the time, voltages and their exact rates to a directional
    /// derivative. If any input depends on circuit state, leave the entire
    /// expression to the DAE without registering any partial forcing.
    /// For disk replay the next behavioral device must read the returned
    /// row and fingerprint the original expression, including its guards.
    pub fn prescribed_expression_derivative(
        &mut self,
        ports: &[(Node, Node)],
        evaluate: impl Fn(f64, &[f64], &[f64]) -> f64 + Send + Sync + 'static,
        guards: impl IntoIterator<Item = impl Fn(f64, &[f64], &[f64]) -> bool + Send + Sync + 'static>,
    ) -> Option<Node> {
        if self.linearize_sources && !ports.is_empty() {
            return None;
        }
        let inputs = self.guarded_inputs(ports, guards, true)?;
        let binding = PrescribedRate::Expression {
            device: self.devices.len(),
            ports: ports.into(),
        };
        Some(self.stamp_rate(binding, move |t, limit| (inputs.eval(t, limit, &evaluate), None)))
    }

    /// Land on a continuous voltage law's slope changes, including clamps
    /// driven by independent voltages. Keep the original KVL stamp.
    pub fn prescribed_slope_guards(
        &mut self,
        ports: &[(Node, Node)],
        guards: impl IntoIterator<Item = impl Fn(f64, &[f64], &[f64]) -> bool + Send + Sync + 'static>,
    ) {
        self.guarded_inputs(ports, guards, false);
    }

    fn guarded_inputs(
        &mut self,
        ports: &[(Node, Node)],
        guards: impl IntoIterator<Item = impl Fn(f64, &[f64], &[f64]) -> bool + Send + Sync + 'static>,
        rate_source: bool,
    ) -> Option<Arc<Inputs>> {
        let paths = ports
            .iter()
            .map(|&(p, n)| self.prescribed_path(p, n))
            .collect::<Option<Vec<_>>>()?;
        let inputs: Vec<Vec<_>> = paths
            .into_iter()
            .map(|path| {
                path.into_iter()
                    .map(|(index, sign)| {
                        if rate_source {
                            self.register_rate_source(index);
                        }
                        (sign, self.sources[index].2.clone())
                    })
                    .collect()
            })
            .collect();
        let inputs = Arc::new(Inputs(inputs));
        for guard in guards {
            let inputs = inputs.clone();
            self.rate_guards
                .push(RateGuard(Arc::new(move |t| inputs.eval(t, SourceLimit::Normal, &guard))));
        }
        Some(inputs)
    }
}

struct Inputs(Vec<Vec<(f64, Source)>>);

impl Inputs {
    fn eval<T>(&self, t: f64, limit: SourceLimit, f: &impl Fn(f64, &[f64], &[f64]) -> T) -> T {
        let mut data = vec![0.; 2 * self.0.len()];
        let (values, rates) = data.split_at_mut(self.0.len());
        for (i, path) in self.0.iter().enumerate() {
            for (sign, wave) in path {
                let (time, value) = limit.pwl_sample(wave, t).unwrap_or_else(|| (t, wave.value(t)));
                values[i] += sign * value;
                rates[i] += sign * wave.slope(time);
            }
        }
        f(t, values, rates)
    }
}

// Expression knees can jump the rate between two waveform breakpoints.
// Land on the first representable instant on the new side, so the same
// left-limit and fixed-charge projection used for PWL applies there too.
#[derive(Clone)]
pub(super) struct RateGuard(Arc<dyn Fn(f64) -> bool + Send + Sync>);

impl std::fmt::Debug for RateGuard {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("RateGuard")
    }
}

impl RateGuard {
    pub(super) fn changes(&self, start: f64, end: f64) -> bool {
        (self.0)(start) != (self.0)(end)
    }
}

impl Circuit {
    // OSDI keeps charge history per terminal. A quiet sum on the rail
    // cannot establish that those terminals have settled. A structurally
    // reactive pin can even have zero charge at the chosen parameters.
    pub(crate) fn is_builtin_charge_clamp(&self, row: usize) -> bool {
        self.core.q.kind[row] == super::StorageKind::Device
            && !self.core.native_storage[row]
            && self.is_prescribed_voltage(Node(row), GROUND)
    }

    // Pair each prescribed KCL row with its branch current for transient
    // quadrature. A nonlinear load driving a free storage terminal already
    // enters charge LTE there. A capacitor on a prescribed voltage does not
    // provide that check. Decide separately for each current path.
    pub(crate) fn prescribed_current_rows(&self) -> Vec<(usize, usize)> {
        if !self.has_behavioral_sources() && !self.has_pn_junctions() {
            return Vec::new();
        }
        let mut rails = Vec::new();
        let ground = self.core.init.len();
        let mut clamped = vec![false; ground];
        let mut dc = super::circuit_components::Components::new(ground + 1);
        for (law, source) in self.startup_voltage_sources() {
            let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
            if matches!(self.core.sources[source].2, Source::Dc(_))
                && self.transition_index(law.row).is_none()
            {
                dc.join(p.0.min(ground), n.0.min(ground));
            }
            if let Some((rail, _)) = super::circuit_components::grounded_rail(p, n) {
                clamped[rail.0] = true;
                rails.push((rail.0, law.row.0));
            }
        }
        for (_, p, n) in self.ideal_jumpers() {
            dc.join(p.0.min(ground), n.0.min(ground));
        }
        let mut loaded = vec![false; clamped.len()];
        let mut load = |pins: &[Node]| {
            if pins
                .iter()
                .any(|&p| p != GROUND && !clamped[p.0] && self.differential(p.0))
            {
                return;
            }
            for &p in pins {
                if p != GROUND {
                    loaded[p.0] = true;
                }
            }
        };
        for diode in &self.core.diodes {
            load(&[diode.p, diode.n]);
        }
        let mut outputs = Vec::new();
        let mut channels = self.core.mos1_group.iter().peekable();
        for (index, device) in self.core.devices.iter().enumerate() {
            let dev = &device.0;
            if let Some((_, mos)) = channels.next_if(|(i, _)| *i == index) {
                // A free drain sees the channel and drain junction. The
                // source-to-bulk current bypasses it, and vice versa.
                let [d, _, s, _] = mos.terminals;
                if d != s {
                    load(&[d, s]);
                }
                // A fixed junction drop gives constant current. Selecting
                // its rail would instead measure curvature of the channel
                // already controlled by the free terminal's charge.
                dev.dc_junctions(&mut |p, n, isat, _| {
                    if isat > 0. && dc.root(p.0.min(ground)) != dc.root(n.0.min(ground)) {
                        load(&[p, n]);
                    }
                });
                continue;
            }
            if !dev.has_nonlinear_resist() {
                continue;
            }
            // Read-only controls (including a MOS gate) cannot carry the
            // load current. Use structural support even at a cutoff bias.
            let pins = dev.nodes();
            outputs.clear();
            if dev.behavioral_source().is_some() {
                outputs.extend(pins.iter().take(2));
            } else {
                for (row, &p) in pins.iter().enumerate() {
                    if (0..pins.len()).any(|col| dev.resist_entry(row, col)) {
                        outputs.push(p);
                    }
                }
            }
            load(&outputs);
        }
        rails.retain(|&(i, _)| loaded[i]);
        rails
    }

    pub(crate) fn limit_rate_crossings(&self, start: f64, mut end: f64) -> f64 {
        for guard in &self.core.rate_guards {
            let side = (guard.0)(start);
            if (guard.0)(end) == side {
                continue;
            }
            let mut left = start;
            while left.next_up() < end {
                let mid = left.midpoint(end);
                if (guard.0)(mid) == side {
                    left = mid;
                } else {
                    end = mid;
                }
            }
        }
        end
    }
}
