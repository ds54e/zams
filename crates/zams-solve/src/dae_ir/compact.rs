//! Reuse terminal laws only. F1 owns projection, accumulation and solves.
use crate::{error, DeviceEval, EvalPoint, LocalStamp, Mos1};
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

    fn ac_partials(
        &self,
        at: DaeEvalContract<'_>,
        out: &mut super::adjoint::AcStamp,
    ) -> crate::Result<()> {
        use super::adjoint::Axis;
        let pins = self.model.terminals.map(|node| node.0);
        let x = pins.map(|i| at.voltage(i));
        self.model.check_ac_bias(&x)?;
        let mut s = self.scratch.lock().unwrap();
        // Keep four independent local axes until after differentiating,
        // including both axes of a source/bulk tie.
        for (i, pin) in pins.into_iter().enumerate() {
            if pin != GROUND {
                self.model.ac_jacobian_partial(&x, i, &mut s);
                out.mos1(Axis::Bias(pin), pins, &s);
            }
        }
        let point = EvalPoint {
            x: &x,
            time: 0.,
            init_lim: false,
            enable_lim: false,
            tran: false,
        };
        for (param, (_, _, partial)) in [Mos1Param::W, Mos1Param::L]
            .into_iter()
            .zip(self.model.geometry_partials())
        {
            partial.evaluate(&point, &mut s);
            out.mos1(Axis::Mos1(param), pins, &s);
        }
        for (param, axis) in [(Mos1Param::Vto, "vth0"), (Mos1Param::Kp, "kp")] {
            self.model.process_stamp(&x, axis, &mut s);
            out.mos1(Axis::Mos1(param), pins, &s);
        }
        Ok(())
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
            power += law.density(at.frequency_hz()).unwrap();
        }
        out.noise(slots.sources[0], power);
    }
}

/// Quasi-static Berkeley BSIM4 with independent (TNOIMOD=0) spectra.
/// Each probe is rebuilt from the same recipe with its own native state.
pub struct Bsim4 {
    arena: Box<Mutex<OsdiArena>>,
    rows: Vec<usize>,
    sources: Vec<[usize; 2]>,
    time: f64,
    gmin: f64,
}

impl Bsim4 {
    pub fn new(arena: OsdiArena) -> Self {
        Self::try_at(arena, 0., 0.).expect("BSIM4 requires independent noise spectra")
    }

    pub(crate) fn try_at(mut arena: OsdiArena, time: f64, gmin: f64) -> crate::Result<Self> {
        let rows: Vec<_> = arena
            .scatter()
            .local_to_external
            .iter()
            .map(|&i| i as usize)
            .collect();
        // Freeze descriptor order including sources silent at zero bias.
        // spectral_noise rejects coherent spectra before any slots are bound.
        let sources: Vec<_> = arena
            .spectral_noise(&vec![0.; rows.len()], 1.)
            .map_err(|e| error(format!("unsupported BSIM4 noise: {e}")))?
            .into_iter()
            .map(|(p, n, _)| [node(p), node(n)])
            .collect();
        if sources.is_empty() {
            return Err(error("missing BSIM4 noise descriptors"));
        }
        Ok(Self {
            arena: Box::new(Mutex::new(arena)),
            rows,
            sources,
            time,
            gmin,
        })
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
            .sources
            .extend(self.sources.iter().map(|&pins| b.noise(pins)));
        slots
    }

    fn eval(&self, slots: &Projection, at: DaeEvalContract<'_>, out: &mut Stamp<'_>) {
        // Request Q and C even in DC so the initial charge is available.
        let flags = match at.mode() {
            EvalMode::Ac => abi::ANALYSIS_AC,
            EvalMode::Tran => abi::ANALYSIS_TRAN,
            _ => abi::ANALYSIS_DC,
        };
        let mut arena = self.arena.lock().unwrap();
        let s = arena
            .eval_dae_mapped(at.x, &self.rows, self.time, flags, self.gmin, true)
            .unwrap();
        assert!(!s.limited);
        slots.put(out, s.f, s.q, s.jr, s.jq);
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
