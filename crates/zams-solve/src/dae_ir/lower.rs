//! Fixed-time lowering of physical DAE stamps. This module lives under
//! circuit for read-only access to the frozen laws and their path ranks.
#![forbid(unsafe_code)]

use super::{flow, ChargeModel, Circuit, DcTerms, Diode};
use crate::dae_ir::{
    self as ir, Binder, Branch, Builder, DaeEvalContract as At, DeviceIr, Entry, EvalMode,
    GenericAssembler, Law, LevelOne, Slot, Stamp,
};
use crate::{error, DeviceEval, EvalPoint, LocalStamp, Result};
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};

/// A generic assembly with the shipped circuit's reduction rules. All
/// coefficients and independent drives are bound, so pass an empty p slice.
pub struct LoweredCircuit {
    ir: ir::Circuit<GenericAssembler>,
    folds: Vec<Fold>,
    mos: Vec<usize>,
    compensated: bool,
    has_native: bool,
}

#[derive(Default, Clone, Copy)]
struct Fold {
    // Native models form one subtotal, even on aliased descriptor pins.
    native: usize,
    linear_c: usize,
}

impl LoweredCircuit {
    pub fn assembly_threads(&self) -> usize {
        self.ir.assembly_threads()
    }

    /// The zero-based MOS1 registration index resolves to its IR path.
    pub fn mos1_parameter(&self, index: usize, parameter: ir::Mos1Param) -> Option<ir::ParamId> {
        Some(ir::ParamId::Mos1 {
            path: *self.mos.get(index)?,
            parameter,
        })
    }

    pub fn assemble_dp(&mut self, at: At<'_>, id: ir::ParamId) -> Result<(Vec<f64>, Vec<f64>)> {
        self.ir.assemble_dp(at, id)
    }

    /// Physical DAE probe. The snapshot does not contain a noise or
    /// transient-history model. Independent drives are already included in F.
    pub fn assemble(&mut self, at: At<'_>) -> &ir::Assembly {
        assert_ne!(
            at.mode(),
            EvalMode::Noise,
            "lowering supports DAE stamps only"
        );
        let mut folds = self.folds.iter();
        self.ir.assemble_with(at, |entry, inputs, terms| {
            let fold = folds.next().unwrap();
            let add = |seed, indices: &[usize]| indices.iter().fold(seed, |v, &i| v + terms[i]);
            if matches!(entry, Entry::C(..)) {
                // C adds linear, then the native subtotal, then prepared.
                let (linear, rest) = inputs.split_at(fold.linear_c);
                let (native, local) = rest.split_at(fold.native);
                return add(add(0., linear) + add(0., native), local);
            }
            let (local, native) = inputs.split_at(inputs.len() - fold.native);
            let subtotal = add(0., native);
            if self.compensated && matches!(entry, Entry::F(_)) {
                let (mut value, mut tail) = (0., 0.);
                for term in local.iter().map(|&i| terms[i]).chain([subtotal]) {
                    let (next, low) = crate::linear::two_sum(value, term);
                    value = next;
                    tail += low;
                }
                return value + tail;
            }
            // The CSR charge product has -0 as its empty sum. Do not
            // discard that sign by injecting it into a fresh +0 accumulator.
            let seed = if matches!(entry, Entry::Q(_)) {
                -0.
            } else {
                0.
            };
            let value = add(seed, local);
            if fold.native == 0 && !(self.has_native && matches!(entry, Entry::Q(_))) {
                value
            } else {
                value + subtotal
            }
        })
    }
}

/// The physical residual forms a voltage difference *before* multiplication,
/// even though the corresponding matrix has already folded parallel links.
struct Link {
    pins: [usize; 2],
    control: [usize; 2],
    gain: f64,
}

impl DeviceIr for Link {
    type Slots = Branch<0, 0>;
    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        b.branch(Law::Flow, self.pins, [], [])
    }
    fn eval(&self, slots: &Self::Slots, at: At<'_>, out: &mut Stamp<'_>) {
        let [a, b] = self.control.map(|i| at.voltage(i));
        out.put(*slots, self.gain * (a - b), [], []);
    }
}

struct Drive {
    pins: [usize; 2],
    dc: f64,
    tran: f64,
}

impl DeviceIr for Drive {
    type Slots = Branch<0, 0>;
    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        b.branch(Law::Flow, self.pins, [], [])
    }
    fn eval(&self, slots: &Self::Slots, at: At<'_>, out: &mut Stamp<'_>) {
        let value = if at.mode() == EvalMode::Tran {
            self.tran
        } else {
            self.dc
        };
        out.put(*slots, -value, [], []);
    }
}

struct Junction(Diode);

impl DeviceIr for Junction {
    type Slots = Branch<2, 0>;
    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        let pins = [self.0.p.0, self.0.n.0];
        b.branch(Law::Flow, pins, pins, [])
    }
    fn eval(&self, slots: &Self::Slots, at: At<'_>, out: &mut Stamp<'_>) {
        let (_, i, g) = self.0.operating_point(at.x);
        out.put(*slots, i, [g, -g], []);
    }
}

// Use the original sparse row product, including compensated floating plates.
// Computing each capacitor's Q separately would change the rounding order.
struct Linear {
    q: ChargeModel,
    jac: Vec<(Entry, f64)>,
}

impl DeviceIr for Linear {
    type Slots = (Vec<Slot>, Vec<Slot>);
    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        (
            (0..self.q.lin.dim())
                .map(|i| b.scalar(Entry::Q(i)))
                .collect(),
            self.jac.iter().map(|&(entry, _)| b.scalar(entry)).collect(),
        )
    }
    fn eval(&self, slots: &Self::Slots, at: At<'_>, out: &mut Stamp<'_>) {
        for (i, &slot) in slots.0.iter().enumerate() {
            out.scalar(slot, self.q.linear_row(i, at.x));
        }
        for (&slot, &(_, v)) in slots.1.iter().zip(&self.jac) {
            out.scalar(slot, v);
        }
    }
}

// Only registered junction charge laws and built-in BSIM4 tiles use this
// adapter. Never accept an arbitrary DeviceEval based on its terminal count.
struct Local {
    model: Arc<dyn DeviceEval>,
    scratch: Mutex<(Vec<f64>, LocalStamp)>,
}

impl DeviceIr for Local {
    type Slots = ir::Projection;
    fn bind(&self, b: &mut Binder<'_>) -> Self::Slots {
        ir::Projection::device(b, &*self.model)
    }

    fn eval(&self, slots: &Self::Slots, at: At<'_>, out: &mut Stamp<'_>) {
        let mut guard = self.scratch.lock().unwrap();
        let (x, s) = &mut *guard;
        x.clear();
        x.extend(self.model.nodes().iter().map(|n| at.voltage(n.0)));
        self.model.clear_stamp(s);
        let point = EvalPoint {
            x,
            time: 0.,
            init_lim: false,
            enable_lim: false,
            tran: at.mode() == EvalMode::Tran,
        };
        assert!(!self.model.evaluate(&point, s).limited);
        slots.put(out, &s.f, &s.q, &s.jf, &s.jq);
    }
}

fn validate(c: &Circuit) -> Result<()> {
    let core = &c.core;
    let reject = |what: &str| Err(error(format!("unsupported DAE lowering: {what}")));
    if !core.inductors.is_empty() {
        return reject("inductor");
    }
    if core.kvl.iter().any(|k| k.source.is_some()) {
        return reject("voltage source");
    }
    if core.controlled_sources != 0 {
        return reject("controlled source");
    }
    if !c.switches.is_empty() {
        return reject("switch");
    }
    if !core.numerical_shunts.is_empty() {
        return reject("permanent numerical shunt");
    }
    if !core.shorts.is_empty() || c.evolution.is_some() || !core.q.derivatives.is_empty() {
        return reject("projected or differentiated equations");
    }
    if !core.tlines.is_empty()
        || !core.delay_taps.is_empty()
        || !c.channels.is_empty()
        || !core.ports.is_empty()
        || !core.norton_ports.is_empty()
        || !c.drivers.is_empty()
        || !c.transitions.is_empty()
        || !core.smooth.is_empty()
        || core.has_behavioral_sources
    {
        return reject("line, port, driver or behavioral source");
    }
    if c.has_meyer_gates()
        || core
            .mos1_group
            .iter()
            .any(|(_, m)| !m.ac_charge_integrable())
    {
        return reject("non-integrable Meyer gate");
    }
    if core
        .diode_instances
        .iter()
        .any(|d| !matches!(d, super::DiodeInstance::Standard(_)))
    {
        return reject("foundry diode");
    }
    let known = core.mos1_group.len() + core.diode_charge_count + core.bsim4_batches.len();
    if known != core.devices.len() {
        return reject(&format!(
            "unported DeviceEval ({} registered, {known} recognized)",
            core.devices.len()
        ));
    }
    if core.recipes.len() != core.layouts.len() || core.osdi_absdelay {
        return reject("delayed or unmatched OSDI instance");
    }
    for (i, (recipe, _)) in core.recipes.iter().enumerate() {
        if !recipe.model.eq_ignore_ascii_case("bsim4_ecl") {
            return reject(&format!("OSDI instance {i} ({})", recipe.model));
        }
    }
    Ok(())
}

/// Freeze independent current drives at t = 0 and retain all MNA indices.
pub fn try_lower_circuit(c: &Circuit, workers: usize) -> Result<LoweredCircuit> {
    try_lower_circuit_at(c, workers, 0.)
}

/// Freeze the physical equations at a finite source sample time, without
/// reading a workspace, solution, residual or tangent from the solver.
pub fn try_lower_circuit_at(c: &Circuit, workers: usize, time: f64) -> Result<LoweredCircuit> {
    if workers == 0 || !time.is_finite() {
        return Err(error("invalid DAE worker count or source time"));
    }
    validate(c)?;
    let core = &c.core;
    let dim = core.init.len();
    let mut b = Builder::<GenericAssembler>::new(dim, 0, workers);
    let diode_start = 1 + core.linear_branches.len() + core.sources.len();
    let local_start = diode_start + core.diodes.len();
    let native_start = local_start + core.devices.len();

    // For lexical netlists the solver can interleave individual fixed G
    // contributions with device derivatives. Recover those ranks once.
    let mut jac = Vec::new();
    let mut ranks = BTreeMap::<(Entry, usize), std::collections::VecDeque<usize>>::new();
    if let Some(plan) = &core.g.plan {
        plan.visit_jacobian(|i, j, rank, term| {
            let entry = Entry::J(i, j);
            let path = match term {
                flow::Term::Fixed(g) => {
                    jac.push((entry, g));
                    0
                }
                flow::Term::Junction(d, _) => diode_start + d,
                flow::Term::Derivative(d, _) => local_start + d,
                _ => unreachable!(),
            };
            ranks.entry((entry, path)).or_default().push_back(rank);
        });
    }
    for i in 0..dim {
        for &(j, g) in core.g.row(i) {
            if !ranks.contains_key(&(Entry::J(i, j), 0)) {
                jac.push((Entry::J(i, j), g));
            }
        }
        for &(j, v) in core.q.lin.row(i) {
            jac.push((Entry::C(i, j), v));
        }
    }
    b.push(Linear {
        q: core.q.clone(),
        jac,
    });
    for &(p, n, a, z, gain) in &core.linear_branches {
        b.push(Link {
            pins: [p.0, n.0],
            control: [a.0, z.0],
            gain,
        });
    }
    for (index, (p, n, _)) in core.sources.iter().enumerate() {
        b.push(Drive {
            pins: [p.0, n.0],
            dc: c.source_value(DcTerms::CLEAN, index, time, false),
            tran: c.source_value(DcTerms::CLEAN, index, time, true),
        });
    }
    for d in &core.diodes {
        b.push(Junction(d.clone()));
    }
    let mut mos = Vec::new();
    let mut channels = core.mos1_group.iter().peekable();
    for (index, dev) in core.devices.iter().enumerate() {
        if let Some((_, m)) = channels.next_if(|(i, _)| *i == index) {
            mos.push(local_start + index);
            b.push(LevelOne::new((**m).clone()));
        } else {
            b.push(Local {
                model: dev.0.clone(),
                scratch: Mutex::default(),
            });
        }
    }
    for (i, (recipe, _)) in core.recipes.iter().enumerate() {
        let arena = c.osdi_probe_arena(i)?;
        if arena
            .scatter()
            .local_to_external
            .iter()
            .any(|&r| r as usize >= dim)
        {
            return Err(error(format!("unmapped BSIM4 terminal on instance {i}")));
        }
        b.push(ir::NativeDae::new(arena, time, recipe.gmin));
    }
    let mut folds = BTreeMap::<Entry, Fold>::new();
    b.project_inputs(|entry, key| {
        let path = key.path;
        if matches!(entry, Entry::Noise(..)) {
            return false;
        }
        // The shipped Q pass skips purely resistive devices altogether.
        // Adding their zero charge would erase the sign on empty rows.
        if (local_start..native_start).contains(&path)
            && matches!(entry, Entry::Q(_))
            && !core.devices[path - local_start].0.has_nonlinear_charge()
        {
            return false;
        }
        let fold = folds.entry(entry).or_default();
        if path >= native_start {
            fold.native += 1;
        }
        if matches!(entry, Entry::C(..)) {
            // Reserve rank zero for the reduced linear C.
            if path == 0 {
                fold.linear_c += 1;
            } else if path >= native_start {
                key.path = 1 + path - native_start;
            } else {
                key.path += core.recipes.len();
            }
        }
        if let Some(queue) = ranks.get_mut(&(entry, path)) {
            key.path = queue.pop_front().expect("bound Jacobian rank");
        }
        true
    });
    let ir = b.build();
    Ok(LoweredCircuit {
        ir,
        folds: folds.into_values().collect(),
        mos,
        compensated: !core.groups.is_empty(),
        has_native: !core.recipes.is_empty(),
    })
}
