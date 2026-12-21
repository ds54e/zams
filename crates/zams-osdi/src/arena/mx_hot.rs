// SPDX-License-Identifier: Apache-2.0 OR MIT
//! SKY130 MX predictions. Only a native refresh may replace the anchor.
use super::*;
use crate::abi::MxHot as Anchor;

const REVERSE: u8 = 1;
const FAST: u8 = 2;
const JAC: u8 = (CALC_RESIST_JACOBIAN | CALC_REACT_JACOBIAN) as u8;
type Pins = [f64; 11];
const DISTINCT_LAYOUT_3: [u8; 11] = [0, 1, 2, 3, 4, 5, 1, 1, 6, 7, 8];

impl Default for Anchor {
    fn default() -> Self {
        Self {
            caps: 0,
            layout: 0,
            sign: 0,
            map: [0; 11],
            owned: 0,
            gmin: 0.,
            radius: 0.,
            half_slope: 0.,
            vtm: 0.,
            budget: 0.,
            v: [0.; 11],
            dv: [0.; 10],
            state: [0.; 12],
            f: [0.; 11],
            q: [0.; 11],
            jr: [0.; 45],
            jq: [0.; 45],
        }
    }
}

// Generate straight-line operations in setup order. Include source, diagonal
// and zero coefficients. Each multiplication rounds before its addition.
macro_rules! layout {
    ($name:ident, $($r:literal => [$(($i:literal, $c:literal, $slot:literal)),+],)*) => {
        mod $name {
            use super::*;
            pub(super) const CELLS: &[(usize, usize, usize)] = &[$($(($r, $c, $slot)),+,)*];
            pub(super) fn taylor(h: &Anchor, dv: &Pins) -> [Pins; 2] {
                let mut f = h.f;
                let mut q = h.q;
                $(
                    let (mut fr, mut qr) = (f[$r], q[$r]);
                    $(
                        fr += h.jr[$i] * dv[$c];
                        qr += h.jq[$i] * dv[$c];
                    )+
                    f[$r] = fr;
                    q[$r] = qr;
                )*
                [f, q]
            }
        }
    };
}
include!("mx_layout.rs");

fn cells(layout: u8) -> &'static [(usize, usize, usize)] {
    match layout {
        0 => layout_0::CELLS,
        1 => layout_1::CELLS,
        2 => layout_2::CELLS,
        3 => layout_3::CELLS,
        _ => unreachable!(),
    }
}

fn body_cell(state: &[f64; 12]) -> Option<i32> {
    let shift = if state[3] < 0. { state[3] } else { 0. };
    let vg = state[2] - shift;
    let vb = state[1] - shift;
    (vg.abs() <= 1.98 && state[3].abs() <= 1.98 && (-1.95..=0.675).contains(&vb))
        .then(|| ((vb + 1.95) / (2.10 / 12.)) as i32)
}

// Mirror sky130_bias_fast. Without limiting the native prepass uses
// positive-zero history but still reconstructs Vds and the reverse drops.
fn unlimited(h: &Anchor, drops: &Pins, prev: Option<&State>) -> Option<[f64; 12]> {
    let d = if h.layout & 1 != 0 { 4 } else { 0 };
    let sign = f64::from(h.sign);
    let gate = sign * drops[1];
    let drain = sign * drops[d];
    let mut b = sign * drops[8];
    let mut db = sign * drops[10];
    let mut sb = sign * drops[9];
    let gd = gate - drain;
    let bd = b - drain;
    let dbd = db - drain;
    let ds = gate - gd;
    let mut gs = gate;
    let close = |v: f64, old: f64| (v - old).abs() <= 0.01;
    if let Some(p) = prev {
        if p[3] >= 0. {
            if !close(gate, p[2]) || ds < -0.5 || !close(ds, p[3]) {
                return None;
            }
        } else {
            if !close(gd, p[2] - p[3]) || -ds < -0.5 || !close(-ds, -p[3]) {
                return None;
            }
            gs = gd + ds;
        }
    }
    if ds >= 0. {
        if let Some(p) = prev
            && !(close(b, p[1]) && close(db, p[4]) && close(sb, p[6]))
        {
            return None;
        }
    } else {
        let sbd = sb - ds;
        if let Some(p) = prev
            && !(close(bd, p[0]) && close(dbd, p[5]) && close(sbd, p[6] - p[3]))
        {
            return None;
        }
        b = bd + ds;
        db = dbd + ds;
        sb = sbd + ds;
    }
    let s = [
        b - ds,
        b,
        gs,
        ds,
        db,
        db - ds,
        sb,
        gate,
        gate,
        sign * drops[2],
        sign * drops[0],
        h.state[11],
    ];
    (s.iter().all(|x| x.is_finite()) && (gs - ds).is_finite()).then_some(s)
}

// The ABI mirror stays 1216 bytes. Only its address crosses the V1
// boundary. The host owns the publication, even on a native residual
// miss which leaves a Newton reference at a different bias or gmin.
type Compact = [f64; 12]; // includes ground
type State = [f64; 12];

// The committed solve, limiter state and residuals already live in the
// arena. Keep only the part of the replay key those buffers don't encode.
#[derive(Clone, Default)]
struct Published {
    valid: bool,
    tangent: bool,
    limiting: bool,
    needs_validation: bool,
    gmin_bits: u64,
    // An additive lane can clear scratch before an earlier lane fails.
    // Preserve the residuals only on that independent mutable borrow.
    saved: Option<Box<[f64]>>,
}

const MAX_AGE: u8 = 8;
// Use 5% of the solver's default 1e-18 C charge tolerance, like the
// native 5% current budget. These are per-device bounds.
const Q_BUDGET: f64 = 5e-20;

#[derive(Clone, Default)]
struct Dormant {
    tolerance: f64,
    norms: [f64; 2],
    // Keep measuring from the point where F/Q was actually evaluated.
    origin: Compact,
    age: u8,
}

fn dormant_tolerance() -> f64 {
    static VOLTS: LazyLock<f64> = LazyLock::new(|| {
        std::env::var("ZAMS_MX_DORMANT_UV")
            .ok()
            .and_then(|s| s.parse::<f64>().ok())
            .filter(|v| v.is_finite() && *v > 0.)
            .unwrap_or(0.)
            * 1e-6
    });
    *VOLTS
}

fn table_cell(s: &State) -> Option<(i32, i32, i32)> {
    let body = body_cell(s)?;
    let vg = s[2] - s[3].min(0.);
    Some((
        ((vg + 1.98) / (3.96 / 112.)) as i32,
        (s[3].abs() / (1.98 / 48.)) as i32,
        body,
    ))
}

impl Dormant {
    fn refresh(&mut self, h: &Anchor, tolerance: f64) {
        self.tolerance = tolerance;
        if self.tolerance == 0. {
            return;
        }
        // Sum absolute coefficients *after* mapping the output row so
        // even tied pins are covered. Round the upper bounds outward.
        let mut rows = [[0.; 2]; 12];
        for (i, &(r, _, _)) in cells(h.layout).iter().enumerate() {
            let row = &mut rows[h.map[r] as usize];
            row[0] = (row[0] + h.jr[i].abs()).next_up();
            row[1] = (row[1] + h.jq[i].abs()).next_up();
        }
        self.norms = [0.; 2];
        for row in rows {
            for (norm, value) in self.norms.iter_mut().zip(row) {
                if !value.is_finite() {
                    self.tolerance = 0.;
                    return;
                }
                *norm = norm.max(value);
            }
        }
    }

    fn permits(
        &self,
        h: &Anchor,
        (last_pins, last_state): (&Compact, &State),
        pins: &Compact,
        state: &State,
        dv: &Pins,
        remainder: f64,
    ) -> bool {
        if self.age >= MAX_AGE {
            return false;
        }
        let Some(cell) = table_cell(state) else {
            return false;
        };
        if Some(cell) != table_cell(&h.state) || Some(cell) != table_cell(last_state) {
            return false;
        }
        // Bound both the last step and the total displacement since the
        // last computed F/Q. The latter includes the actual rounded Taylor
        // coordinates, so source motion cannot escape the row-norm bound.
        if self.age != 0
            && pins
                .iter()
                .zip(last_pins)
                .any(|(a, b)| (a - b).abs() > self.tolerance)
        {
            return false;
        }
        let src = if h.layout & 2 != 0 { 5 } else { 2 };
        let s = h.map[src] as usize;
        let mut motion = 0.0_f64;
        for (j, &row) in h.map.iter().enumerate() {
            if j == src {
                continue;
            }
            let r = row as usize;
            let anchor = h.dv[j - usize::from(j > src)];
            let old = (self.origin[r] - self.origin[s]) - anchor;
            motion = motion
                .max((dv[j] - old).abs())
                .max((pins[r] - self.origin[r]).abs());
        }
        motion = motion.max((pins[s] - self.origin[s]).abs());
        let [jr, jq] = self.norms;
        motion <= self.tolerance
            && ((jr * motion.next_up()).next_up() + remainder).next_up() < h.budget
            && (jq * motion.next_up()).next_up() < Q_BUDGET
    }
}

pub(super) struct MxHot {
    pub(super) anchor: Anchor,
    last: Published,
    dormant: Option<Box<Dormant>>,
}

// Published alone is not a replay key. The live solve and F/Q scratch may
// both have been overwritten by the branch we are abandoning.
pub(super) struct Snapshot {
    hot: MxHot,
    pins: Compact,
    state: State,
}

impl Snapshot {
    pub(super) fn capture(arena: &OsdiArena, hot: &MxHot) -> Self {
        let mut hot = hot.clone_for_snapshot();
        if hot.last.valid && hot.last.saved.is_none() {
            hot.last.saved = Some(
                arena
                    .storage
                    .values(residual_pair(&arena.model().layout))
                    .into(),
            );
        }
        Self {
            hot,
            pins: arena.storage.values(arena.prev_solve()).try_into().unwrap(),
            state: arena.state_values().try_into().unwrap(),
        }
    }

    pub(super) fn restore(&self, arena: &mut OsdiArena) -> MxHot {
        let mut hot = self.hot.clone_for_snapshot();
        if hot.last.valid {
            if identical(&self.state, arena.state_values().try_into().unwrap()) {
                arena
                    .storage
                    .values_mut(arena.prev_solve())
                    .copy_from_slice(&self.pins);
            } else {
                hot.forget_stamp();
            }
        }
        hot
    }
}

impl Default for MxHot {
    fn default() -> Self {
        Self {
            anchor: Anchor::default(),
            last: Published::default(),
            dormant: (dormant_tolerance() > 0.).then(Box::default),
        }
    }
}

// Keep speculative hits off committed buffers until earlier native lanes
// succeed. A replay does not need to stage or reduce any F/Q rows.
pub(super) enum Prediction {
    Replay,
    Dormant(State),
    Anchor(State),
    Taylor(State, [Pins; 2]),
}

#[inline]
fn identical(a: &Compact, b: &Compact) -> bool {
    a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}

impl MxHot {
    pub(super) fn clone_for_snapshot(&self) -> Self {
        Self {
            // All other ABI fields are plain numbers. The host Jacobian
            // slots, unlike the coefficients, belong to the live batch.
            anchor: Anchor {
                owned: 0,
                ..self.anchor
            },
            last: self.last.clone(),
            dormant: self.dormant.clone(),
        }
    }

    pub(super) fn forget_stamp(&mut self) {
        self.anchor.owned = 0;
        self.last = Published::default();
    }

    pub(super) fn invalidate_anchor(&mut self) {
        self.forget_stamp();
        self.anchor.caps = 0;
        if let Some(d) = &mut self.dormant {
            **d = Dormant::default();
        }
    }

    pub(super) fn before_write<const STAMP: bool>(
        &mut self,
        buffer: Buffer<STAMP>,
        layout: &Layout,
        storage: &Storage,
        current: usize,
    ) {
        if !self.last.valid {
            return;
        }
        if STAMP {
            if buffer.off < layout.lim[0].off && self.last.saved.is_none() {
                self.last.saved = Some(storage.values(residual_pair(layout)).into());
            }
        } else if buffer.off == layout.state[current].off || buffer.off == layout.solve[current].off
        {
            self.last = Published::default();
        }
    }

    // A failed identity proof still needs the native limiter and bypass
    // decision. Only report MX_MISS when native bypass must also miss.
    fn predict(
        &self,
        arena: &OsdiArena,
        flags: u32,
        jac: bool,
        gmin: f64,
    ) -> std::result::Result<Prediction, u32> {
        let pins: &Compact = arena.storage.values(arena.input()).try_into().unwrap();
        let prev: Option<&State> =
            (flags & ENABLE_LIM != 0).then(|| arena.state_values().try_into().unwrap());
        let last = &self.last;
        let compatible = || {
            last.valid
                && (!jac || last.tangent)
                && last.gmin_bits == gmin.to_bits()
                && last.limiting == prev.is_some()
        };
        let committed: &Compact = arena.storage.values(arena.prev_solve()).try_into().unwrap();
        // Check a single voltage before comparing the entire compact solve.
        // Mutable access to committed history revokes the key in before_write.
        if pins[1].to_bits() == committed[1].to_bits()
            && compatible()
            && identical(pins, committed)
            && self.dormant.as_ref().is_none_or(|d| d.age < MAX_AGE)
            && (!last.needs_validation || arena.mx_finite(last))
        {
            return Ok(Prediction::Replay);
        }
        let h = &self.anchor;
        if h.layout > 3 || h.caps == 0 {
            return Err(0);
        }
        let has_jac = h.caps & JAC == JAC;
        if (!has_jac && (jac || h.caps & FAST == 0))
            || h.gmin.to_bits() != gmin.to_bits()
            || !gmin.is_finite()
            || prev.is_some_and(|p| p.iter().any(|x| !x.is_finite()))
        {
            return Err(MX_MISS);
        }
        let v = if h.map == DISTINCT_LAYOUT_3 {
            let [d, g, s, b, dp, sp, bp, sb, db, ..] = *pins;
            [d, g, s, b, dp, sp, g, g, bp, sb, db]
        } else {
            h.map.map(|row| pins[row as usize])
        };
        if !v.iter().all(|x| x.is_finite()) {
            return Err(MX_MISS);
        }
        let anchor = |state| {
            if h.f.iter().chain(&h.q).all(|x| x.is_finite()) {
                Ok(Prediction::Anchor(state))
            } else {
                Err(0)
            }
        };
        let reverse = h.caps & REVERSE != 0;
        if v[1].to_bits() == h.v[1].to_bits()
            && v.map(f64::to_bits) == h.v.map(f64::to_bits)
            && reverse == prev.is_some_and(|p| p[3] < 0.)
            && prev.is_none_or(|p| identical(p, &h.state))
        {
            return anchor(h.state);
        }
        let src = if h.layout & 2 != 0 { 5 } else { 2 };
        let d = if h.layout & 1 != 0 { 4 } else { 0 };
        let mut drops = [0.; 11];
        let mut dv = [0.; 11];
        let mut delta = 0.0_f64;
        for j in 0..11 {
            if j == src {
                continue;
            }
            drops[j] = v[j] - v[src];
            dv[j] = drops[j] - h.dv[j - usize::from(j > src)];
            if !dv[j].is_finite() {
                return Err(0);
            }
            delta = delta.max(dv[j].abs());
        }
        if delta > h.radius {
            return Err(MX_MISS);
        }
        let state = unlimited(h, &drops, prev).ok_or(0u32)?;
        if (state[3] < 0.) != reverse
            || (h.state[3] < 0.) != reverse
            || body_cell(&state) != body_cell(&h.state)
        {
            return Err(MX_MISS);
        }
        if delta == 0. {
            // Common-mode shifts must also preserve every rounded G*V drop.
            if drops
                .iter()
                .enumerate()
                .filter(|&(j, _)| j != src)
                .zip(h.dv)
                .any(|((_, a), b)| a.to_bits() != b.to_bits())
                || cells(h.layout)
                    .iter()
                    .any(|&(r, c, _)| (v[c] - v[r]).to_bits() != (h.v[c] - h.v[r]).to_bits())
            {
                return Err(MX_MISS);
            }
            return anchor(state);
        }
        if !has_jac {
            return Err(MX_MISS);
        }
        let swing = delta
            .max((dv[1] - dv[d]).abs())
            .max((dv[8] - dv[d]).abs())
            .max((dv[10] - dv[d]).abs());
        let remainder = h.half_slope * swing * swing / h.vtm;
        if remainder.partial_cmp(&h.budget) != Some(std::cmp::Ordering::Less) {
            return Err(MX_MISS);
        }
        if let Some(d) = &self.dormant
            && d.tolerance > 0.
            && compatible()
            && last.tangent
            && (!last.needs_validation || arena.mx_finite(last))
            && d.permits(
                h,
                (committed, arena.state_values().try_into().unwrap()),
                pins,
                &state,
                &dv,
                remainder,
            )
        {
            return Ok(Prediction::Dormant(state));
        }
        let fq = match h.layout {
            0 => layout_0::taylor(h, &dv),
            1 => layout_1::taylor(h, &dv),
            2 => layout_2::taylor(h, &dv),
            _ => layout_3::taylor(h, &dv),
        };
        if !fq.iter().flatten().all(|x| x.is_finite()) {
            return Err(MX_MISS);
        }
        Ok(Prediction::Taylor(state, fq))
    }
}

// Compact F/Q buffers include the ground sentinel and are adjacent.
fn residual_pair(l: &Layout) -> StampBuffer {
    let [f, q] = l.residual;
    debug_assert_eq!(q.off, f.off + f.len * size_of::<f64>());
    StampBuffer {
        off: f.off,
        len: f.len + q.len,
    }
}

fn reduce(map: &[u8; 11], f: &Pins, q: &Pins, dst: &mut [f64]) {
    let dst: &mut [Compact; 2] = dst.as_chunks_mut::<12>().0.try_into().unwrap();
    // Layout 3 with distinct external terminals. The two gate aliases
    // still contribute in native order, including their signed zeros.
    if *map == DISTINCT_LAYOUT_3 {
        for (out, x) in dst.iter_mut().zip([f, q]) {
            *out = [
                0. + x[0],
                0. + x[1] + x[6] + x[7],
                0. + x[2],
                0. + x[3],
                0. + x[4],
                0. + x[5],
                0. + x[8],
                0. + x[9],
                0. + x[10],
                0.,
                0.,
                0.,
            ];
        }
    } else {
        *dst = [[0.; 12]; 2];
        for (j, &row) in map.iter().enumerate() {
            dst[0][row as usize] += f[j];
            dst[1][row as usize] += q[j];
        }
    }
}

impl OsdiArena {
    pub(super) fn mx_predict(
        &self,
        mode: EvalMode,
        flags: u32,
        gmin: f64,
    ) -> std::result::Result<Prediction, u32> {
        let Transient::BerkeleyBatch { hot: Some(h), .. } = &self.transient else {
            return Err(0);
        };
        h.predict(self, flags, mode == EvalMode::Newton, gmin)
    }

    // Defer validation of a native publication until it could be reused.
    // Native overwrite leaves inactive compact rows untouched.
    fn mx_finite(&self, last: &Published) -> bool {
        let n = self.active_nodes();
        let fq = last
            .saved
            .as_deref()
            .unwrap_or_else(|| self.storage.values(residual_pair(&self.model().layout)));
        let (f, q) = fq.split_at(12);
        self.storage
            .values(self.prev_solve())
            .iter()
            .chain(self.state_values())
            .chain(&f[..n])
            .chain(&q[..n])
            .all(|v| v.is_finite())
    }

    pub(super) fn mx_record_native(&mut self, flags: u32, gmin: f64, ret: u32) {
        let Transient::BerkeleyBatch { hot: Some(h), .. } = &mut self.transient else {
            unreachable!()
        };
        if h.anchor.caps == 0 || ret & (EVAL_RET_FLAG_LIM | RET_CUTOFF) != 0 || !gmin.is_finite() {
            h.last = Published::default();
            return;
        }
        let l = &self.lib.models[self.id].layout;
        let next = (!self.current) as usize;
        let limiting = flags & ENABLE_LIM != 0;
        // History orientation can change the rounded reverse drops even
        // at identical pins. Check the old history before it becomes scratch.
        let prev = self.storage.values(l.state[self.current as usize]);
        let valid = !limiting
            || ((prev[3] < 0.) == (self.storage.values(l.state[next])[3] < 0.)
                && prev.iter().all(|x| x.is_finite()));
        h.last = Published {
            valid,
            limiting,
            tangent: ret & RET_JAC_RESIDENT != 0,
            needs_validation: true,
            gmin_bits: gmin.to_bits(),
            saved: None,
        };
        if let Some(d) = &mut h.dormant {
            if h.last.tangent && ret & RET_ANCHOR_HIT == 0 {
                d.refresh(&h.anchor, dormant_tolerance());
            }
            d.age = 0;
            d.origin.copy_from_slice(self.storage.values(l.solve[next]));
        }
    }

    pub(super) fn mx_publish(&mut self, mode: EvalMode, flags: u32, out: &Prediction) -> u32 {
        let Transient::BerkeleyBatch {
            hot: Some(h),
            jac_resident,
            ..
        } = &mut self.transient
        else {
            unreachable!()
        };
        let l = &self.lib.models[self.id].layout;
        let next = (!self.current) as usize;
        let anchor = &h.anchor;
        let last = &mut h.last;
        let mut bits = match out {
            Prediction::Replay | Prediction::Dormant(_) => {
                last.needs_validation = false;
                if let Some(saved) = last.saved.take() {
                    self.storage
                        .values_mut(residual_pair(l))
                        .copy_from_slice(&saved);
                }
                if let Prediction::Dormant(state) = out {
                    h.dormant.as_mut().unwrap().age += 1;
                    self.storage
                        .values_mut(l.state[next])
                        .copy_from_slice(state);
                } else {
                    if let Some(d) = &mut h.dormant
                        && d.age != 0
                    {
                        d.age += 1;
                    }
                    self.storage
                        .copy(l.state[self.current as usize], l.state[next]);
                }
                RET_DORMANT_EXACT
            }
            Prediction::Anchor(state) | Prediction::Taylor(state, _) => {
                let (f, q, bits) = match out {
                    Prediction::Taylor(_, [f, q]) => (f, q, RET_TAYLOR),
                    _ => (&anchor.f, &anchor.q, 0),
                };
                reduce(&anchor.map, f, q, self.storage.values_mut(residual_pair(l)));
                self.storage
                    .values_mut(l.state[next])
                    .copy_from_slice(state);
                let limiting = flags & ENABLE_LIM != 0;
                *last = Published {
                    valid: !limiting
                        || (self.storage.values(l.state[self.current as usize])[3] < 0.)
                            == (state[3] < 0.),
                    limiting,
                    tangent: anchor.caps & JAC == JAC,
                    needs_validation: false,
                    gmin_bits: anchor.gmin.to_bits(),
                    saved: None,
                };
                if let Some(d) = &mut h.dormant {
                    d.age = 0;
                    d.origin.copy_from_slice(self.storage.values(l.solve[next]));
                }
                bits
            }
        };
        if mode == EvalMode::Newton {
            if !*jac_resident {
                for (target, src) in l.jac.into_iter().zip([&anchor.jr, &anchor.jq]) {
                    let dst = self.storage.values_mut(target);
                    dst.fill(0.);
                    for (i, &(_, _, slot)) in cells(anchor.layout).iter().enumerate() {
                        dst[slot] = 0.0 + src[i];
                    }
                }
            }
            bits |= RET_ANCHOR_HIT | RET_UNCHANGED_JAC | RET_JAC_RESIDENT;
        } else if *jac_resident {
            bits |= RET_JAC_RESIDENT;
        }
        bits
    }
}

#[test]
fn dormant_bounds_include_tied_rows_charge_and_cumulative_motion() {
    // A controlled tangent isolates each gate from the other budgets.
    let mut h = Anchor {
        map: [0, 0, 2, 3, 0, 2, 0, 0, 4, 5, 6],
        budget: 1e-12,
        ..Anchor::default()
    };
    let mut last = [0.; 12];
    let mut d = Dormant::default();
    let permits = |d: &Dormant, h: &Anchor, last: &Compact, step: f64| {
        let mut pins = [0.; 12];
        pins[0] = step;
        let dv = h.map.map(|r| pins[r as usize]);
        d.permits(h, (last, &h.state), &pins, &h.state, &dv, 0.)
    };
    // Opposite signs on different native rows cannot cancel in the bound.
    h.jq[0] = 3e-14;
    h.jq[5] = -3e-14;
    d.refresh(&h, 5e-6);
    assert!(permits(&d, &h, &last, 0.5e-6));
    assert!(!permits(&d, &h, &last, 1e-6));
    h.jq.fill(0.);
    h.jr[0] = 6e-7;
    h.jr[5] = -6e-7;
    d.refresh(&h, 5e-6);
    assert!(!permits(&d, &h, &last, 1e-6));
    h.jr.fill(0.);
    d.refresh(&h, 5e-6);
    assert!(permits(&d, &h, &last, 3e-6));
    last[0] = 3e-6;
    d.age = 1;
    assert!(!permits(&d, &h, &last, 6e-6));
    assert!(!permits(&d, &h, &last, -3e-6));
    h.jq[0] = f64::NAN;
    d.refresh(&h, 5e-6);
    assert_eq!(d.tolerance, 0.);
}
