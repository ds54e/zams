//! Reuse terminal laws only. F1 owns projection, accumulation and solves.
use crate::{detmath, DeviceEval, EvalPoint, LocalStamp, Mos1};
use std::sync::Mutex;
use zams_osdi::{abi, OsdiArena};

use super::{
    Binder, DaeEvalContract, DeviceIr, Entry, EvalMode, Mos1Param, ParamId, Slot, Stamp, GROUND,
};

/// Project compact residuals and sparse Jacobian positions once, retaining
/// all descriptor duplicates for the path-ordered gather.
#[derive(Default)]
pub struct Projection {
    rows: Vec<(usize, Slot, Slot)>,
    j: Vec<(usize, Slot)>,
    c: Vec<(usize, Slot)>,
    sources: Vec<Slot>,
}

impl Projection {
    fn new(b: &mut Binder<'_>, rows: &[usize]) -> Self {
        let mut slots = Self::default();
        for (i, &r) in rows.iter().enumerate() {
            if r != GROUND {
                assert!(r < b.dim);
                slots
                    .rows
                    .push((i, b.scalar(Entry::F(r)), b.scalar(Entry::Q(r))));
            }
        }
        slots
    }

    pub(crate) fn device(b: &mut Binder<'_>, model: &dyn DeviceEval) -> Self {
        let pins: Vec<_> = model.nodes().iter().map(|n| n.0).collect();
        let mut slots = Projection::new(b, &pins);
        for (i, &r) in pins.iter().enumerate() {
            for (j, &c) in pins.iter().enumerate() {
                if r == GROUND || c == GROUND {
                    continue;
                }
                if model.resist_entry(i, j) {
                    slots.j.push((pins.len() * i + j, b.scalar(Entry::J(r, c))));
                }
                if model.charge_entry(i, j) {
                    slots.c.push((pins.len() * i + j, b.scalar(Entry::C(r, c))));
                }
            }
        }
        slots
    }

    pub(crate) fn put(&self, out: &mut Stamp<'_>, f: &[f64], q: &[f64], j: &[f64], c: &[f64]) {
        for &(i, flow, charge) in &self.rows {
            out.scalar(flow, f[i]);
            out.scalar(charge, q[i]);
        }
        for &(k, slot) in &self.j {
            out.scalar(slot, j[k]);
        }
        for &(k, slot) in &self.c {
            out.scalar(slot, c[k]);
        }
    }
}

/// Ward–Dutton MOS1. Scratch belongs to this instance, never to the reference circuit.
pub struct LevelOne {
    model: Box<Mos1>,
    scratch: Box<Mutex<LocalStamp>>,
}

impl LevelOne {
    pub fn new(model: Mos1) -> Self {
        assert!(model.ac_charge_integrable());
        Self {
            model: Box::new(model),
            scratch: Box::default(),
        }
    }
}

impl DeviceIr for LevelOne {
    type Slots = Projection;

    fn bind(&self, b: &mut Binder<'_>) -> Projection {
        let pins = self.model.terminals.map(|node| node.0);
        let mut slots = Projection::device(b, &*self.model);
        slots.sources.push(b.noise([pins[0], pins[2]]));
        slots
    }

    fn eval(&self, slots: &Projection, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        let x = self.model.terminals.map(|node| at.voltage(node.0));
        let p = EvalPoint {
            x: &x,
            time: 0.,
            init_lim: false,
            enable_lim: false,
            tran: at.mode() == EvalMode::Tran,
        };
        let mut s = self.scratch.lock().unwrap();
        assert!(!self.model.evaluate(&p, &mut s).limited);
        slots.put(out, &s.f, &s.q, &s.jf, &s.jq);
    }

    fn eval_dp(
        &self,
        slots: &Projection,
        at: DaeEvalContract<'_>,
        id: ParamId,
        out: &mut Stamp<'_>,
    ) -> bool {
        let ParamId::Mos1 { parameter, .. } = id else {
            return false;
        };
        let x = self.model.terminals.map(|node| at.voltage(node.0));
        let p = EvalPoint {
            x: &x,
            time: 0.,
            init_lim: false,
            enable_lim: false,
            tran: false,
        };
        let mut s = self.scratch.lock().unwrap();
        match parameter {
            Mos1Param::W | Mos1Param::L => {
                // Differentiated coefficients retain overlap terms, excluding
                // the independent junction areas and saturation currents.
                let partials = self.model.geometry_partials();
                partials[usize::from(parameter == Mos1Param::L)]
                    .2
                    .evaluate(&p, &mut s);
            }
            Mos1Param::Kp => self.model.process_stamp(&x, "kp", &mut s),
            Mos1Param::Vto => {
                // Signed VTO shifts intrinsic overdrive like -Vg in both
                // polarities. Geometric overlaps do not move with threshold.
                let mut intrinsic = (*self.model).clone();
                intrinsic.cgdo = 0.;
                intrinsic.cgso = 0.;
                intrinsic.cgbo = 0.;
                intrinsic.evaluate(&p, &mut s);
            }
        }
        for &(i, flow, charge) in &slots.rows {
            let (df, dq) = if parameter == Mos1Param::Vto {
                (-s.jf[4 * i + 1], -s.jq[4 * i + 1])
            } else {
                (s.f[i], s.q[i])
            };
            out.scalar(flow, df);
            out.scalar(charge, dq);
        }
        true
    }

    fn eval_noise(&self, slots: &Projection, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        let x = self.model.terminals.map(|node| at.voltage(node.0));
        let white = self.model.white_noise_sources(&x).unwrap();
        let colored = self.model.flicker_noise_sources(&x).unwrap();
        let mut power = white[0].2;
        for (_, _, law) in colored {
            power += law.pwr / detmath::pow(at.frequency_hz(), law.exp);
        }
        out.noise(slots.sources[0], power);
    }
}

/// Quasi-static Berkeley BSIM4 with independent (TNOIMOD=0) spectra.
/// Each probe is rebuilt from the same recipe with its own native state.
pub struct Bsim4 {
    arena: Box<Mutex<OsdiArena>>,
    rows: Vec<usize>,
}

impl Bsim4 {
    pub fn new(arena: OsdiArena) -> Self {
        let rows = arena
            .scatter()
            .local_to_external
            .iter()
            .map(|&i| i as usize)
            .collect();
        Self {
            arena: Box::new(Mutex::new(arena)),
            rows,
        }
    }
}

fn node(i: u32) -> usize {
    if i == abi::GROUND {
        GROUND
    } else {
        i as usize
    }
}

impl DeviceIr for Bsim4 {
    type Slots = Projection;

    fn bind(&self, b: &mut Binder<'_>) -> Projection {
        let mut slots = self.bind_dae(b);
        let mut arena = self.arena.lock().unwrap();
        // spectral_noise rejects coherent sources. Freeze the descriptor
        // order even for sources that vanish at the binding bias.
        for (p, n, _) in arena
            .spectral_noise(&vec![0.; self.rows.len()], 1.)
            .unwrap()
        {
            slots.sources.push(b.noise([node(p), node(n)]));
        }
        assert!(!slots.sources.is_empty());
        slots
    }

    fn eval(&self, slots: &Projection, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        self.eval_at(slots, at, out, 0., 0.);
    }

    fn eval_noise(&self, slots: &Projection, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        let x: Vec<_> = self.rows.iter().map(|&i| at.x[i]).collect();
        let psd = self
            .arena
            .lock()
            .unwrap()
            .spectral_noise(&x, at.frequency_hz())
            .unwrap();
        assert_eq!(psd.len(), slots.sources.len());
        for (&slot, (_, _, value)) in slots.sources.iter().zip(psd) {
            out.noise(slot, value);
        }
    }
}

impl Bsim4 {
    fn bind_dae(&self, b: &mut Binder<'_>) -> Projection {
        let mut slots = Projection::new(b, &self.rows);
        let arena = self.arena.lock().unwrap();
        let map = arena.scatter();
        for k in map.active_jacobian_indices() {
            let (i, j) = map.jacobian[k];
            let (r, c) = (self.rows[i as usize], self.rows[j as usize]);
            slots.j.push((k, b.scalar(Entry::J(r, c))));
            slots.c.push((k, b.scalar(Entry::C(r, c))));
        }
        slots
    }

    fn eval_at(
        &self,
        slots: &Projection,
        at: DaeEvalContract<'_>,
        out: &mut Stamp<'_>,
        time: f64,
        gmin: f64,
    ) {
        // Request Q and C even in DC so the initial charge is available.
        let flags = match at.mode() {
            EvalMode::Ac => abi::ANALYSIS_AC,
            EvalMode::Tran => abi::ANALYSIS_TRAN,
            _ => abi::ANALYSIS_DC,
        };
        let mut arena = self.arena.lock().unwrap();
        let s = arena
            .eval_dae_mapped(at.x, &self.rows, time, flags, gmin, true)
            .unwrap();
        assert!(!s.limited);
        slots.put(out, s.f, s.q, s.jr, s.jq);
    }
}

/// Lowered DAE-only instance. Binding needs no noise capability or PSD
/// probe, including for correlated-noise models.
pub(crate) struct NativeDae {
    model: Bsim4,
    time: f64,
    gmin: f64,
}

impl NativeDae {
    pub(crate) fn new(arena: OsdiArena, time: f64, gmin: f64) -> Self {
        Self {
            model: Bsim4::new(arena),
            time,
            gmin,
        }
    }
}

impl DeviceIr for NativeDae {
    type Slots = Projection;
    fn bind(&self, b: &mut Binder<'_>) -> Projection {
        self.model.bind_dae(b)
    }
    fn eval(&self, slots: &Projection, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        self.model.eval_at(slots, at, out, self.time, self.gmin);
    }
}
