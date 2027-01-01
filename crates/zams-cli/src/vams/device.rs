use std::sync::Arc;
use zams_solve::{
    CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node, PowerLaw, GROUND,
};
use zams_vams::{
    typed::{BranchValue, Capabilities, DEFAULT_TEMPERATURE_K},
    Diagnostic, Span, TypedAnalogIr,
};

/// An elaborated current law bound to solver terminals in IR voltage order.
/// Each call returns instantaneous currents and charges. The solver owns
/// integration history, including rejected steps.
#[derive(Clone, Debug)]
pub struct TypedDevice {
    ir: Arc<TypedAnalogIr>,
    nodes: Vec<Node>,
    resist_pattern: Vec<bool>,
    charge_pattern: Vec<bool>,
    kelvin: f64,
    has_delay: bool,
    legacy_fingerprint: bool,
}

impl TypedDevice {
    /// Smooth current and charge laws have no evaluator-owned history. The
    /// simulator checkpoints their charges and any positive-duration taps.
    pub fn supports_checkpoint(ir: &TypedAnalogIr) -> bool {
        let caps = ir.capabilities();
        if caps.contains(Capabilities::CHECKPOINT) {
            return true;
        }
        if caps.bits() & (Capabilities::PIECEWISE | Capabilities::IDT) != 0 {
            return false;
        }
        caps.bits() & (Capabilities::MEMORYLESS | Capabilities::DDT | Capabilities::ABSDELAY) != 0
    }

    /// Supply one circuit node per entry in `ir.nodes()`. The implicit
    /// reference, when used, gets its own terminal for the return stamp.
    pub fn new(ir: Arc<TypedAnalogIr>, nodes: Vec<Node>) -> Result<Self, Diagnostic> {
        Self::at_temperature(ir, nodes, DEFAULT_TEMPERATURE_K)
    }

    /// Bind this instance at the deck point's operating temperature in kelvin.
    pub fn at_temperature(
        ir: Arc<TypedAnalogIr>,
        nodes: Vec<Node>,
        kelvin: f64,
    ) -> Result<Self, Diagnostic> {
        Self::with_builder(ir, nodes, kelvin, None, false)
    }

    /// Allocate private solver taps and integrator unknowns for this instance.
    pub fn bind(
        builder: &mut CircuitBuilder,
        ir: Arc<TypedAnalogIr>,
        nodes: Vec<Node>,
        kelvin: f64,
    ) -> Result<Self, Diagnostic> {
        Self::with_builder(ir, nodes, kelvin, Some(builder), true)
    }

    /// Static analyses freeze initial assignments without running timers.
    pub fn bind_static(
        builder: &mut CircuitBuilder,
        ir: Arc<TypedAnalogIr>,
        nodes: Vec<Node>,
        kelvin: f64,
    ) -> Result<Self, Diagnostic> {
        Self::with_builder(ir, nodes, kelvin, Some(builder), false)
    }

    fn with_builder(
        ir: Arc<TypedAnalogIr>,
        mut nodes: Vec<Node>,
        kelvin: f64,
        mut builder: Option<&mut CircuitBuilder>,
        transient: bool,
    ) -> Result<Self, Diagnostic> {
        if !kelvin.is_finite() || kelvin <= 0. {
            return Err(Diagnostic::error(
                "VAMS-BIND001",
                Span::default(),
                "expected a finite positive temperature in kelvin",
            ));
        }
        if nodes.len() != ir.nodes().len() {
            return Err(Diagnostic::error(
                "VAMS-BIND001",
                Span::default(),
                "expected one solver terminal per typed node",
            ));
        }
        let has_delay = !ir.delay_taps().is_empty();
        let mut ir = if let Some(first) = ir.delay_taps().first() {
            let builder = builder.as_deref_mut().ok_or_else(|| {
                Diagnostic::error(
                    "VAMS-BIND001",
                    first.span,
                    "use TypedDevice::bind to allocate absdelay taps",
                )
            })?;
            // Validate the rewritten law before changing the caller's circuit.
            // Its extra terminals are (launch, output) pairs in site order.
            let (bound, _) = (*ir)
                .clone()
                .bind_delay_taps(vec![(); nodes.len()], |_| Ok(((), ())))?;
            bound.validate_current_law()?;
            for site in ir.delay_taps() {
                let tap = builder
                    .delay_tap(site.td)
                    .map_err(|e| Diagnostic::error("VAMS-BIND001", site.span, e.to_string()))?;
                nodes.extend([tap.a, tap.y]);
            }
            Arc::new(bound)
        } else {
            ir.validate_current_law()?;
            ir
        };
        // A linear ddt(C*V) should not switch every independent storage
        // row in the circuit to nonlinear charge error control.
        if ir.capabilities().contains(Capabilities::DDT) && ir.integrator_sites().len() == 0 {
            if let Some(b) = builder.as_deref_mut() {
                let terminal = |i: Option<usize>| i.map_or(GROUND, |i| nodes[i]);
                Arc::make_mut(&mut ir).extract_capacitors(|p, n, c| {
                    b.capacitor(terminal(p), terminal(n), c);
                });
            }
        }
        if let Some(site) = ir.integrator_sites().next() {
            let builder = builder.as_deref_mut().ok_or_else(|| {
                Diagnostic::error(
                    "VAMS-BIND001",
                    site,
                    "use TypedDevice::bind to allocate idt auxiliary unknowns",
                )
            })?;
            nodes.extend(ir.integrator_ics().map(|ic| {
                let node = builder.aux_unknown();
                if let Some(ic) = ic {
                    // Q = state is linear. Expose its unit slope to the solver's
                    // bias-limited LTE control, even without other capacitors.
                    builder.capacitor(node, GROUND, 1.);
                    builder.ic(node, ic);
                }
                node
            }));
        }
        let charge_inputs = if ir.has_branch_charge() {
            ir.charge_inputs()
        } else {
            Vec::new()
        };
        if ir.capabilities().bits() & (Capabilities::EVENTS | Capabilities::TRANSITION) != 0 {
            let b = builder.ok_or_else(|| {
                Diagnostic::error(
                    "VAMS-BIND001",
                    Span::default(),
                    "use TypedDevice::bind to allocate event slots",
                )
            })?;
            super::events::bind(b, &ir, &mut nodes, kelvin, transient, &charge_inputs)?;
        }
        let ground = nodes.len();
        if ir.uses_reference() || ir.integrator_sites().len() > 0 {
            nodes.push(GROUND);
        }
        let m = nodes.len();
        let branch_pattern = |inputs: &[Vec<Option<usize>>]| {
            let mut pattern = vec![false; m * m];
            for (row, cols) in ir.contributions().iter().zip(inputs) {
                if row.positive != row.negative {
                    for r in [row.positive, row.negative] {
                        for c in cols {
                            pattern[r.unwrap_or(ground) * m + c.unwrap_or(ground)] = true;
                        }
                    }
                }
            }
            pattern
        };
        let currents = ir.current_inputs();
        let (branches, integrators) = currents.split_at(ir.contributions().len());
        let mut resist_pattern = branch_pattern(branches);
        for (i, (cols, ic)) in integrators.iter().zip(ir.integrator_ics()).enumerate() {
            let r = ir.nodes().len() + i;
            // The transient residual is -u. With an explicit IC the DC
            // residual is state - ic. Neither reads unrelated branch currents.
            for col in cols {
                resist_pattern[r * m + col.unwrap_or(ground)] = true;
            }
            if ic.is_some() {
                resist_pattern[r * m + r] = true;
            }
        }
        let mut charge_pattern = Vec::new();
        if ir.integrator_ics().any(|ic| ic.is_none()) || ir.has_branch_charge() {
            charge_pattern = branch_pattern(&charge_inputs);
            for (i, ic) in ir.integrator_ics().enumerate() {
                if ic.is_some() {
                    continue;
                }
                let r = ir.nodes().len() + i;
                charge_pattern[r * m + r] = true;
                charge_pattern[ground * m + r] = true;
            }
        }
        Ok(Self {
            ir,
            nodes,
            resist_pattern,
            charge_pattern,
            kelvin,
            has_delay,
            legacy_fingerprint: false,
        })
    }
    /// Match the alternate Debug formatting used by the legacy disk writer.
    pub fn use_legacy_checkpoint_fingerprint(&mut self) {
        self.legacy_fingerprint = true;
    }

    fn noise_inputs<'a>(&self, bias: &'a [f64]) -> zams_solve::Result<&'a [f64]> {
        bias.get(..self.ir.input_count()).ok_or_else(|| {
            zams_api::AmsError::ProtocolViolation("incomplete typed device noise bias".into())
        })
    }

    fn terminal(&self, index: Option<usize>) -> Node {
        index.map_or(GROUND, |i| self.nodes[i])
    }
}

impl DeviceEval for TypedDevice {
    fn needs_supply_seed(&self) -> bool {
        true
    }

    fn allows_dc_prediction(&self) -> bool {
        false
    }

    fn noise_capability(&self) -> zams_solve::NoiseCapability {
        self.ir.noise_capability()
    }

    fn checkpoint_fingerprint(&self) -> Option<u64> {
        if !Self::supports_checkpoint(&self.ir) {
            return None;
        }
        let law = if self.legacy_fingerprint {
            // TypedAnalogIr's Debug implementation omits source locations.
            zams_solve::fnv1a(zams_solve::FNV_OFFSET, format!("{:#?}", self.ir).as_bytes())
        } else {
            self.ir.fingerprint()
        };
        Some(zams_solve::fnv1a(law, &self.kelvin.to_le_bytes()))
    }

    fn white_noise_sources(&self, bias: &[f64]) -> zams_solve::Result<Vec<(Node, Node, f64)>> {
        if self.ir.noise_rows().is_empty() {
            return Ok(Vec::new());
        }
        let powers = self
            .ir
            .noise_powers(self.noise_inputs(bias)?, self.kelvin)
            .map_err(|d| zams_api::AmsError::ProtocolViolation(d.to_string()))?;
        Ok(self
            .ir
            .noise_rows()
            .iter()
            .zip(powers)
            .map(|(row, power)| {
                (
                    self.terminal(row.positive),
                    self.terminal(row.negative),
                    power,
                )
            })
            .collect())
    }

    fn flicker_noise_sources(
        &self,
        bias: &[f64],
    ) -> zams_solve::Result<Vec<(Node, Node, PowerLaw)>> {
        let rows = self.ir.flicker_rows();
        if rows.is_empty() {
            return Ok(Vec::new());
        }
        let laws = self
            .ir
            .flicker_powers(self.noise_inputs(bias)?, self.kelvin)
            .map_err(|d| zams_api::AmsError::ProtocolViolation(d.to_string()))?;
        Ok(rows
            .iter()
            .zip(laws)
            .map(|(row, (pwr, exp))| {
                (
                    self.terminal(row.positive),
                    self.terminal(row.negative),
                    PowerLaw { pwr, exp },
                )
            })
            .collect())
    }

    fn damping(&self, old: &[f64], new: &[f64]) -> f64 {
        let n = self.ir.input_count();
        self.ir.damping(&old[..n], &new[..n], self.kelvin)
    }

    fn nodes(&self) -> &[Node] {
        &self.nodes
    }

    fn supports_adjoint(&self) -> bool {
        !self.has_delay && self.ir.capabilities().contains(Capabilities::ADJOINT)
    }

    fn is_time_invariant(&self) -> bool {
        true
    }

    fn has_constant_jacobian(&self) -> bool {
        !self.has_delay && self.ir.has_constant_jacobian()
    }

    fn soa_time_resolved(&self) -> bool {
        // A smooth terminal ramp can drive a narrow peak through a nonlinear
        // typed law. Its input mesh gives no bound on the output peak width.
        false
    }

    fn has_nonlinear_resist(&self) -> bool {
        true
    }

    fn has_nonlinear_charge(&self) -> bool {
        !self.charge_pattern.is_empty()
    }

    fn resist_entry(&self, row: usize, col: usize) -> bool {
        self.resist_pattern[row * self.nodes.len() + col]
    }

    fn charge_entry(&self, row: usize, col: usize) -> bool {
        self.has_nonlinear_charge() && self.charge_pattern[row * self.nodes.len() + col]
    }

    fn evaluate_ac(&self, point: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags {
        self.stamp(point, out, false)
    }
    fn evaluate(&self, point: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags {
        self.stamp(point, out, !point.tran)
    }
}
impl TypedDevice {
    fn stamp(&self, point: &EvalPoint<'_>, out: &mut LocalStamp, dc: bool) -> EvalFlags {
        let m = self.nodes.len();
        let ground = self.ir.input_count();
        out.clear(m);
        let Ok(mut values) = self
            .ir
            .evaluate_at_temperature(&point.x[..ground], self.kelvin)
        else {
            // DeviceEval has no error return. A non-finite stamp makes the
            // initial validation or Newton solve reject an invalid bias.
            out.f.fill(f64::NAN);
            out.q.fill(f64::NAN);
            out.jf.fill(f64::NAN);
            out.jq.fill(f64::NAN);
            return EvalFlags::default();
        };
        let voltage_count = self.ir.nodes().len();
        for (i, (value, ic)) in values
            .integrators
            .iter_mut()
            .zip(self.ir.integrator_ics())
            .enumerate()
        {
            if let Some(ic) = ic {
                // The linear capacitor already supplies Q and its Jacobian.
                value.q = 0.;
                value.dq_dv.fill(0.);
                if dc {
                    value.f = point.x[voltage_count + i] - ic;
                    value.df_dv.fill(0.);
                    value.df_dv[voltage_count + i] = 1.;
                }
            }
        }
        let mut stamp = |r: usize, sign: f64, value: &BranchValue| {
            out.f[r] += sign * value.f;
            out.q[r] += sign * value.q;
            for (c, (df, dq)) in value.df_dv.iter().zip(&value.dq_dv).enumerate() {
                out.jf[r * m + c] += sign * df;
                out.jq[r * m + c] += sign * dq;
            }
            if ground < m {
                // Only electrical voltages shift with the reference potential.
                out.jf[r * m + ground] -= sign * value.df_dv[..voltage_count].iter().sum::<f64>();
                out.jq[r * m + ground] -= sign * value.dq_dv[..voltage_count].iter().sum::<f64>();
            }
        };
        for (branch, value) in self.ir.contributions().iter().zip(&values.branches) {
            if branch.positive != branch.negative {
                stamp(branch.positive.unwrap_or(ground), 1., value);
                stamp(branch.negative.unwrap_or(ground), -1., value);
            }
        }
        for (site, value) in values.integrators.iter().enumerate() {
            stamp(voltage_count + site, 1., value);
            // The reference return balances Q = z and anchors the state for
            // charge projection without grounding other floating charge pairs.
            stamp(ground, -1., value);
        }
        EvalFlags::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use zams_vams::compile_typed_vams;

    #[test]
    fn binding_delay_before_idt_keeps_charge_and_state_columns_distinct() {
        let ir = compile_typed_vams(
            "module m(inout electrical p);
             analog I(p) <+ idt(V(p)) + ddt(absdelay(limexp(V(p)), 1n));
             endmodule",
            &Default::default(),
        )
        .unwrap();
        let mut builder = CircuitBuilder::new();
        let p = builder.node("p");
        let device = TypedDevice::bind(&mut builder, Arc::new(ir), vec![p], 300.).unwrap();
        // The tap inserts launch and output between the voltage and the state.
        let mut stamp = LocalStamp::default();
        device.evaluate(
            &EvalPoint {
                x: &[1., 0., 3., 5., 0.],
                time: 2e-9,
                init_lim: false,
                enable_lim: false,
                tran: true,
            },
            &mut stamp,
        );
        let e = 1_f64.exp();
        assert_eq!(stamp.f, [5., -e, 0., -1., -5. + e + 1.]);
        assert_eq!(stamp.q, [3., 0., 0., 5., -8.]);
        assert_eq!(&stamp.jf[5..10], &[-e, 0., 0., 0., e]);
        assert_eq!(&stamp.jq[..5], &[0., 0., 1., 0., -1.]);
        assert_eq!(&stamp.jq[15..20], &[0., 0., 0., 1., 0.]);
        for (i, &slope) in stamp.jq.iter().enumerate() {
            if slope != 0. {
                assert!(device.charge_entry(i / 5, i % 5));
            }
        }
    }

    #[test]
    fn transient_typed_white_noise_has_thermal_rc_variance() -> zams_solve::Result<()> {
        use zams_solve::{Config, Method, Simulator};
        const R: f64 = 1024.;
        const H: f64 = 1. / (1_u64 << 30) as f64;
        // With H = 2RC the trapezoidal RC update forgets the previous voltage.
        const C: f64 = H / (2. * R);
        const K_B: f64 = 1.380649e-23;
        let ir = compile_typed_vams(
            &format!("module m(inout electrical p); analog I(p) <+ V(p)/{R} + white_noise(4*{K_B:e}*$temperature/{R}); endmodule"),
            &Default::default(),
        )
        .unwrap();
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.capacitor(p, GROUND, C);
        let device = TypedDevice::new(Arc::new(ir), vec![p]).unwrap();
        assert!(device.has_constant_jacobian());
        b.device(Box::new(device));
        let config = Config {
            method: Method::SpiceTrap,
            white_noise_seed: Some(12345),
            initial_step: H,
            max_step: H,
            adaptive: false,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        const N: usize = 4096;
        let (mut sum, mut squares) = (0., 0.);
        for i in 1..=N + 16 {
            sim.advance(i as f64 * H)?;
            if i > 16 {
                let v = sim.voltage(p);
                sum += v;
                squares += v * v;
            }
        }
        let variance = squares / N as f64 - (sum / N as f64).powi(2);
        let expected = K_B * DEFAULT_TEMPERATURE_K / C;
        assert!(
            (variance / expected - 1.).abs() < 0.08,
            "{variance} vs {expected}"
        );
        Ok(())
    }

    #[test]
    fn transient_noise_rejects_active_typed_flicker() {
        use zams_solve::{Config, Method, Simulator};
        let ir = compile_typed_vams(
            "module m(inout electrical p); analog I(p) <+ V(p) + flicker_noise(1e-20, 1); endmodule",
            &Default::default(),
        ).unwrap();
        let mut builder = CircuitBuilder::new();
        let p = builder.node("p");
        let device = TypedDevice::new(Arc::new(ir), vec![p]).unwrap();
        assert_eq!(
            device.noise_capability(),
            zams_solve::NoiseCapability::Colored
        );
        builder.device(Box::new(device));
        let config = Config {
            method: Method::SpiceTrap,
            white_noise_seed: Some(1),
            ..Default::default()
        };
        let mut sim = Simulator::new(builder.build().unwrap(), config, vec![], true).unwrap();
        let error = sim.advance(1e-9).unwrap_err();
        assert!(error.to_string().contains("flicker"), "{error}");
        assert_eq!(sim.time, 0.);
    }

    #[test]
    fn adjoint_record_rejects_an_unqualified_typed_device_before_stepping() {
        use zams_solve::{adjoint::AdjointTape, CircuitBuilder, Simulator};
        let ir = compile_typed_vams(
            "module m(inout electrical p); analog I(p) <+ V(p) > 0 ? 2*V(p) : V(p); endmodule",
            &Default::default(),
        )
        .unwrap();
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let device = TypedDevice::new(Arc::new(ir), vec![p]).unwrap();
        assert!(!device.has_constant_jacobian());
        b.device(Box::new(device));
        let mut sim = Simulator::new(b.build().unwrap(), Default::default(), vec![], true).unwrap();
        let error = AdjointTape::record(&mut sim, 1e-9).err().unwrap();
        assert!(error.to_string().contains("ADJOINT"));
        assert_eq!(sim.time, 0.);
        let error = zams_solve::adjoint::CellTape::record(&mut sim, 1e-9, &[], |_, _| vec![])
            .err()
            .unwrap();
        assert!(error.to_string().contains("ADJOINT"));
        assert_eq!(sim.time, 0.);
    }

    #[test]
    fn fixed_knee_device_damps_argument_steps_and_replays_on_an_adjoint_tape() {
        use zams_solve::{adjoint::AdjointTape, Simulator};
        let ir = compile_typed_vams(
            "module m(inout electrical p); analog I(p) <+ 1e-12*(limexp(V(p)/$vt)-1)
                + ddt(1e-12*V(p)) + white_noise($temperature*1e-24); endmodule",
            &Default::default(),
        )
        .unwrap();
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let device = TypedDevice::new(Arc::new(ir), vec![p]).unwrap();
        assert_eq!(
            device.noise_capability(),
            zams_solve::NoiseCapability::WhiteOnly
        );
        assert!(device.supports_adjoint());
        let alpha = device.damping(&[0., 0.], &[5., 0.]);
        assert!(alpha > 0. && alpha < 1.);
        assert_eq!(device.damping(&[0., 0.], &[1e-4, 0.]), 1.);
        assert_eq!(device.damping(&[2., 0.], &[5., 0.]), 1.);
        b.resistor(p, GROUND, 1e3);
        b.device(Box::new(device));
        let circuit = b.build().unwrap();
        assert!(circuit.periodic_memoryless());
        let h = 1e-9;
        let config = zams_solve::Config {
            method: zams_solve::Method::BackwardEuler,
            initial_step: h,
            max_step: h,
            adaptive: false,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit, config, vec![], true).unwrap();
        let tape = AdjointTape::record(&mut sim, h).unwrap();
        let map = tape.backward(&[1.]).unwrap();
        assert_eq!(map.samples.len(), 2);
        // Unit current in the endpoint residual of one BE step at zero bias.
        let vt = DEFAULT_TEMPERATURE_K * (1.380649e-23 / 1.602176634e-19);
        let expected = 1. / (1e-3 + 1e-12 / vt + 1e-12 / h);
        let actual = map.samples[1].lambda[0] * h / 2.;
        assert!(
            (actual / expected - 1.).abs() < 1e-8,
            "{actual} vs {expected}"
        );
    }

    #[test]
    fn binding_the_same_delay_law_twice_allocates_private_terminals() {
        let ir = Arc::new(
            compile_typed_vams(
                "module m(inout electrical p); analog I(p) <+ absdelay(V(p)**2,37p); endmodule",
                &Default::default(),
            )
            .unwrap(),
        );
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let mut bind = || TypedDevice::bind(&mut b, ir.clone(), vec![p], 300.).unwrap();
        let first = bind();
        let second = bind();
        let [_, a, y, _] = first.nodes() else {
            panic!("expected one delay tap")
        };
        assert_ne!(a, y);
        assert!(!second.nodes().contains(a) && !second.nodes().contains(y));

        // Newton supplies the delayed output in y. Revisiting the same voltage
        // after a later trial reproduces the nonlinear launch and its slope.
        let mut out = LocalStamp::default();
        for (time, input, delayed) in [(0., 2., 7.), (1e-9, -3., 4.), (0., 2., 7.)] {
            first.evaluate(
                &EvalPoint {
                    x: &[input, 0., delayed, 0.],
                    time,
                    init_lim: false,
                    enable_lim: false,
                    tran: true,
                },
                &mut out,
            );
            assert_eq!(out.f[0], delayed);
            assert_eq!(out.f[1], -input.powi(2));
            assert_eq!(out.jf[4], -2. * input);
        }
    }

    #[test]
    fn floating_idt_branch_has_one_auxiliary_row_and_a_reference_return() {
        let ir = compile_typed_vams(
            "module m(inout electrical p,n); analog I(p,n) <+ idt(V(p,n)) + ddt(V(p,n)); endmodule",
            &Default::default(),
        )
        .unwrap();
        let mut builder = CircuitBuilder::new();
        let ports = vec![builder.node("p"), builder.node("n")];
        let device = TypedDevice::bind(&mut builder, Arc::new(ir), ports, 300.).unwrap();
        let point = EvalPoint {
            x: &[4., 1., 7., 0.],
            time: 0.,
            init_lim: false,
            enable_lim: false,
            tran: true,
        };
        let mut out = LocalStamp::default();
        device.evaluate(&point, &mut out);
        assert_eq!(out.f, [7., -7., -3., 3.]);
        assert_eq!(out.q, [3., -3., 7., -7.]);
        assert_eq!(&out.jf[8..12], &[-1., 1., 0., 0.]);
        assert_eq!(&out.jf[..4], &[0., 0., 1., 0.]);
        assert_eq!(&out.jq[8..12], &[0., 0., 1., 0.]);
        assert!(device.charge_entry(2, 2));
        assert!(device.charge_entry(3, 2));
        assert!(!device.charge_entry(0, 2));
    }

    #[test]
    fn signed_rows_accumulate_nonlinear_currents_charges_and_control_derivatives() {
        let ir = compile_typed_vams(
            "module m(inout electrical p,n,s); analog begin
             I(p,n) <+ V(s,n)*V(p,n) + ddt(V(s,n)*V(p,n));
             I(n) <+ V(n)/2 + ddt(3*V(n));
             I(p,n) <+ 2;
             end endmodule",
            &Default::default(),
        )
        .unwrap();
        assert_eq!(ir.nodes(), ["p", "n", "s"]);
        let device = TypedDevice::new(Arc::new(ir), vec![Node(7), Node(1), Node(4)]).unwrap();
        assert!(!device.has_constant_jacobian());
        assert_eq!(device.nodes(), [Node(7), Node(1), Node(4), GROUND]);
        assert!(!device.charge_entry(2, 2));
        assert!(!device.charge_entry(0, 3));
        assert!(device.charge_entry(1, 2));
        let point = EvalPoint {
            x: &[5., 2., 3., 0.],
            time: 0.,
            init_lim: false,
            enable_lim: false,
            tran: true,
        };
        let mut out = LocalStamp::default();
        device.evaluate(&point, &mut out);
        assert_eq!(out.f, [5., -4., 0., -1.]);
        assert_eq!(out.q, [3., 3., 0., -6.]);
        assert_eq!(
            out.jf,
            [1., -4., 3., 0., -1., 4.5, -3., -0.5, 0., 0., 0., 0., 0., -0.5, 0., 0.5]
        );
        assert_eq!(
            out.jq,
            [1., -4., 3., 0., -1., 7., -3., -3., 0., 0., 0., 0., 0., -3., 0., 3.]
        );
    }
}
