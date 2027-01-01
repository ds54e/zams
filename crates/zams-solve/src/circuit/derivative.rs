//! Exact transient forcing for derivatives of prescribed voltages.
use super::{
    Circuit, CircuitBuilder, DerivativeLaw, Node, SmoothCurrent, Source, SourceLimit, GROUND,
};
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
    /// Watch discrete factors in a live behavioral law. A factor can
    /// switch at a continuous knee, so retain the complete law too.
    pub fn derivative_guards(
        &mut self,
        inputs: &[Node],
        law: DerivativeLaw,
        levels: impl IntoIterator<Item = impl Fn(f64, &[f64]) -> f64 + Send + Sync + 'static>,
        value: impl Fn(f64, &[f64]) -> f64 + Send + Sync + 'static,
    ) {
        self.derivative_guards.push(DerivativeGuard {
            law,
            inputs: inputs.into(),
            levels: levels
                .into_iter()
                .map(|f| Box::new(f) as Box<Level>)
                .collect(),
            value: Arc::new(value),
        });
    }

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

    /// Knots of a continuous voltage imposed by one independent PWL source.
    /// Keep a live control when its DC bias or its derivatives are needed.
    pub fn prescribed_pwl_voltage(&self, p: Node, n: Node) -> Option<Vec<(f64, f64)>> {
        if self.linearize_sources {
            return None;
        }
        let path = self.prescribed_path(p, n)?;
        let &[(index, sign)] = path.as_slice() else {
            return None;
        };
        let Source::Pwl(points) = &self.sources[index].2 else {
            return None;
        };
        if self.source_bias.get(index).is_some_and(Option::is_some)
            || points.windows(2).any(|w| w[0].0 >= w[1].0)
        {
            return None;
        }
        Some(points.iter().map(|&(t, v)| (t, sign * v)).collect())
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
            SourceLimit::Incoming {
                onset: Some(td), ..
            } if time >= td => rate(td.next_down(), SourceLimit::Normal),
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
                } else if let Source::Analytic(w) = wave {
                    slope = slope.zip(w.exp_curvature(time)).map(|(s, a)| s + sign * a);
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
        Some(self.stamp_rate(binding, move |t, limit| {
            (inputs.eval(t, limit, &evaluate), None)
        }))
    }

    /// Land on a continuous source law's slope changes, including clamps
    /// driven by independent voltages. Keep the original circuit stamp.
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
            self.rate_guards.push(RateGuard {
                rate_source,
                side: Arc::new(move |t| inputs.eval(t, SourceLimit::Normal, &guard)),
            });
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
                let (time, value) = limit
                    .pwl_sample(wave, t)
                    .unwrap_or_else(|| (t, wave.value(t)));
                values[i] += sign * value;
                rates[i] += sign * wave.slope(time);
            }
        }
        f(t, values, rates)
    }
}

type Level = dyn Fn(f64, &[f64]) -> f64 + Send + Sync;

#[derive(Clone)]
pub(super) struct DerivativeGuard {
    law: DerivativeLaw,
    inputs: Arc<[Node]>,
    levels: Arc<[Box<Level>]>,
    value: Arc<Level>,
}

impl DerivativeGuard {
    // Locate the change of this predicate along the trial chord. Compare
    // the whole law immediately on either side, with all nested predicates
    // evaluated at the same bias. The endpoint charge alone can be unchanged
    // when a capacitance jump drives the voltage in the opposite direction.
    fn limits(
        &self,
        level: &Level,
        mut start: f64,
        first: &[f64],
        mut end: f64,
        last: &[f64],
    ) -> Option<(f64, f64, f64)> {
        let a = level(start, first);
        let b = level(end, last);
        if a == b || !a.is_finite() || !b.is_finite() {
            return None;
        }
        let mut left = first.to_vec();
        let mut right = last.to_vec();
        let mut mid = vec![0.; first.len()];
        for _ in 0..64 {
            let t = start.midpoint(end);
            for ((m, x), y) in mid.iter_mut().zip(&left).zip(&right) {
                *m = x.midpoint(*y);
            }
            if level(t, &mid) == a {
                start = t;
                std::mem::swap(&mut left, &mut mid);
            } else {
                end = t;
                std::mem::swap(&mut right, &mut mid);
            }
        }
        let lo = (self.value)(start, &left);
        let hi = (self.value)(end, &right);
        // The last two biases can be adjacent floats. Estimate the
        // change over that gap on each smooth arm, without including
        // the jump itself or crossing a neighboring predicate.
        let mut variation = |t: f64, x: &[f64], other_t: f64, other: &[f64], value: f64| {
            let probe = t + (t - other_t);
            for ((m, a), b) in mid.iter_mut().zip(x).zip(other) {
                *m = a + (a - b);
            }
            if self.levels.iter().any(|f| f(probe, &mid) != f(t, x)) {
                return 0.;
            }
            let change = ((self.value)(probe, &mid) - value).abs();
            if change.is_finite() {
                change
            } else {
                0.
            }
        };
        let drift =
            variation(start, &left, end, &right, lo).max(variation(end, &right, start, &left, hi));
        Some((lo, hi, drift))
    }
}

impl std::fmt::Debug for DerivativeGuard {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("DerivativeGuard")
    }
}

// Both kinds of guard locate the first representable instant on the new
// side. Only a source prescribing the derivative jumps at a slope change.
#[derive(Clone)]
pub(super) struct RateGuard {
    pub(super) rate_source: bool,
    side: Arc<dyn Fn(f64) -> bool + Send + Sync>,
}

impl std::fmt::Debug for RateGuard {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("RateGuard")
    }
}

impl RateGuard {
    pub(super) fn changes(&self, start: f64, end: f64) -> bool {
        (self.side)(start) != (self.side)(end)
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
        // Treat each isolated return as a local ground for quadrature
        // only. A source from that return to a directly loaded pin must
        // still get the same current check as in the grounded circuit.
        let references = self.local_references(&rails);
        if !references.is_empty() {
            rails.retain(|&(i, _)| !references.contains(&Node(i)));
            for (law, _) in self.startup_voltage_sources() {
                let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
                for (pin, other) in [(p, n), (n, p)] {
                    if pin != GROUND && references.contains(&other) {
                        clamped[pin.0] = true;
                        rails.push((pin.0, law.row.0));
                    }
                }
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

    // At a prescribed voltage jump the ordinary incoming solve sees
    // only the old level. Test both limits of the drive against the same
    // bias so the impulse step can transfer charge before projection.
    pub(crate) fn derivative_drive_step(&self, incoming: &Self, t: f64, x: &[f64]) -> bool {
        if self.core.derivative_guards.is_empty() {
            return false;
        }
        use super::{circuit_components::grounded_rail, evaluate, voltage, EvalMode, LocalStamp};
        let mut left = x.to_vec();
        let mut right = x.to_vec();
        let mut known = std::collections::BTreeSet::from([GROUND]);
        for (law, i) in self.startup_voltage_sources() {
            let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
            if let Some((node, sign)) = grounded_rail(p, n) {
                known.insert(node);
                left[node.0] = sign * incoming.source_value(super::DcTerms::CLEAN, i, t, true);
                right[node.0] = sign * self.source_value(super::DcTerms::CLEAN, i, t, true);
            }
        }
        if left == right {
            return false;
        }
        // Carry both limits through grounded voltage buffers and resistive
        // feeds, including cascades in reverse netlist order.
        let buffers: BTreeMap<_, _> = self
            .core
            .devices
            .iter()
            .filter_map(|device| {
                let dev = &*device.0;
                match dev.nodes() {
                    [GROUND, row, ..]
                        if dev.behavioral_source().is_some() && !dev.has_nonlinear_charge() =>
                    {
                        Some((*row, dev))
                    }
                    _ => None,
                }
            })
            .collect();
        let mut local = Vec::new();
        let mut stamp = LocalStamp::default();
        loop {
            let before = known.len();
            for law in &self.core.kvl {
                let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
                let Some((out, sign)) = grounded_rail(p, n) else {
                    continue;
                };
                if known.contains(&out) {
                    continue;
                }
                if let Some(term) = law.control_term {
                    let (_, _, a, b, gain) = self.core.linear_branches[term];
                    if !known.contains(&a) || !known.contains(&b) {
                        continue;
                    }
                    for bias in [&mut left, &mut right] {
                        bias[out.0] = -sign * gain * (voltage(bias, a) - voltage(bias, b));
                    }
                } else if let Some(&dev) = buffers.get(&law.row) {
                    if !dev.nodes()[2..].iter().all(|n| known.contains(n)) {
                        continue;
                    }
                    for bias in [&mut left, &mut right] {
                        evaluate(dev, t, bias, EvalMode::SAMPLE, &mut local, &mut stamp);
                        bias[out.0] = sign * stamp.f[0];
                    }
                } else {
                    continue;
                }
                known.insert(out);
            }
            // A high-impedance control follows its series resistor. Use
            // incremental KCL so dividers and a standing bias are preserved.
            // Leave storage and rows with unsolved neighbors to the DAE.
            for i in 0..self.physical_unknowns() {
                if known.contains(&Node(i))
                    || self.trap_storage(i)
                    || self.source_branch(i)
                    || self.core.q.derivative_outputs.contains_key(&i)
                {
                    continue;
                }
                let row = self.core.g.row(i);
                let g = self.core.g.get(i, i);
                if g <= 0.
                    || row
                        .iter()
                        .any(|&(j, a)| j != i && a != 0. && !known.contains(&Node(j)))
                {
                    continue;
                }
                for bias in [&mut left, &mut right] {
                    let delta = row
                        .iter()
                        .filter(|&&(j, _)| j != i)
                        .map(|&(j, a)| a * (bias[j] - x[j]))
                        .sum::<f64>();
                    bias[i] = x[i] - delta / g;
                }
                known.insert(Node(i));
            }
            if known.len() == before {
                break;
            }
        }
        let mut steps = self.derivative_steps(t, &left, t, &right);
        steps.next().is_some()
    }

    pub(crate) fn derivative_steps<'a>(
        &'a self,
        start: f64,
        first: &'a [f64],
        end: f64,
        last: &'a [f64],
    ) -> impl Iterator<Item = DerivativeLaw> + 'a {
        let mut left = Vec::new();
        let mut right = Vec::new();
        self.core.derivative_guards.iter().filter_map(move |guard| {
            left.clear();
            right.clear();
            for &node in guard.inputs.iter() {
                left.push(super::voltage(first, node));
                right.push(super::voltage(last, node));
            }
            guard
                .levels
                .iter()
                .any(|level| {
                    let Some((a, b, drift)) = guard.limits(&**level, start, &left, end, &right)
                    else {
                        return false;
                    };
                    // A knee can itself be at zero. Include the chord's
                    // magnitude when allowing for the last rounded midpoint.
                    let scale = a
                        .abs()
                        .max(b.abs())
                        .max((guard.value)(start, &left).abs())
                        .max((guard.value)(end, &right).abs());
                    let roundoff = 64. * f64::EPSILON * scale;
                    // Subtracting nearly equal control voltages can lose
                    // many more bits than the law itself, especially at Q=0.
                    let allowance = match guard.law {
                        DerivativeLaw::Argument(row) => self.absolute_charge_tolerance(row.0),
                        DerivativeLaw::Current => self.current_tolerance(),
                        DerivativeLaw::Voltage => self.core.flux_rate_atol,
                        // Resistance has no absolute current or voltage tolerance.
                        DerivativeLaw::Resistance => 0.,
                        DerivativeLaw::SwitchedVoltage(_) => self.core.tolerances[2],
                    };
                    (a - b).abs() > (roundoff + drift).max(allowance)
                })
                .then_some(guard.law)
        })
    }

    pub(crate) fn prescribed_slope_corner(&self, t: f64) -> bool {
        t > 0.
            && self
                .core
                .rate_guards
                .iter()
                .any(|g| !g.rate_source && g.changes(t.next_down(), t))
    }

    pub(crate) fn limit_rate_crossings(&self, start: f64, mut end: f64) -> f64 {
        for guard in &self.core.rate_guards {
            let side = (guard.side)(start);
            if (guard.side)(end) == side {
                continue;
            }
            let mut left = start;
            while left.next_up() < end {
                let mid = left.midpoint(end);
                if (guard.side)(mid) == side {
                    left = mid;
                } else {
                    end = mid;
                }
            }
        }
        end
    }
}

#[test]
fn issue_2273_quadrature_follows_the_loaded_source() -> crate::Result<()> {
    for (extra, pin, branch) in [
        ("", "drive", "vin"),
        ("Rload ref 0 1k", "ref", "vss"),
        ("Ibias 0 ref 1m", "ref", "vss"),
    ] {
        let c = crate::parse_netlist(&format!(
            "Vss 0 ref 5\nVin drive ref 0.6\nD1 drive ref dm\n.model dm d\n{extra}"
        ))?;
        assert_eq!(
            c.prescribed_current_rows(),
            [(c.node(pin).unwrap().0, c.branch(branch).unwrap().0)],
            "{extra}"
        );
    }
    Ok(())
}

#[test]
fn issue_2273_substrate_leakage_keeps_the_return_current_check() -> crate::Result<()> {
    for (gmin, substrate, extra, grounded) in [
        ("1u", "0", "", true),
        ("0", "0", "", false),
        ("1u", "vee", "", false),
        ("1u", "sub", "Rsub sub 0 1k", true),
    ] {
        let c = crate::parse_netlist(&format!(
            ".options gmin={gmin}
             Vss vee 0 -5
             Vcc vcc vee 5
             Vin i vee pulse(0 3 1u 0.1u 0.1u 2u 5u)
             Rb i b 1k
             Rc vcc c 1k
             Q1 c b vee {substrate} q
             .model q npn(iss=0 cjs=0)
             {extra}"
        ))?;
        let rows = c.prescribed_current_rows();
        let ret = (c.node("vee").unwrap().0, c.branch("vss").unwrap().0);
        assert_eq!(rows.contains(&ret), grounded, "gmin={gmin} sub={substrate}");
    }
    Ok(())
}

#[test]
fn issue_2308_only_floating_storage_cancels_in_the_return() -> crate::Result<()> {
    for (plate, grounded) in [("ref", false), ("0", true)] {
        let c = crate::parse_netlist(&format!(
            "Vm ref 0 0\nD1 a ref dm\nR1 a b 1k\nC1 b {plate} 1u\n.model dm d"
        ))?;
        let rows = c.prescribed_current_rows();
        assert_eq!(rows.len(), usize::from(grounded));
    }
    Ok(())
}
