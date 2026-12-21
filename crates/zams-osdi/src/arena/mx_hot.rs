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
            pub(super) fn taylor(h: &Anchor, dv: &Pins, dst: &mut [f64]) -> std::result::Result<(), u32> {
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
                // Do not disturb the last publication on a failed prediction.
                if !f.iter().chain(&q).all(|x| x.is_finite()) {
                    return Err(MX_MISS);
                }
                reduce(&h.map, &f, &q, dst);
                Ok(())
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
// Only a frozen F/Q replay omits the linear charge term. Affine hits
// apply JQ * dv and use the native first-order remainder below.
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
    // Evaluation epochs are never reissued, even after branch rollback.
    // Zero means no certified first-order reference.
    generation: u64,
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
        if !same_state(&self.state, arena.state_values()) {
            hot.forget_stamp();
        } else if hot.last.valid {
            arena
                .storage
                .values_mut(arena.prev_solve())
                .copy_from_slice(&self.pins);
        }
        hot
    }
}

impl Default for MxHot {
    fn default() -> Self {
        Self {
            anchor: Anchor::default(),
            generation: 0,
            last: Published::default(),
            dormant: (dormant_tolerance() > 0.).then(Box::default),
        }
    }
}

// Only a tag travels through the batch. State always belongs in the next
// solve bank, including for residual calls (snapshots observe that history).
#[derive(Clone, Copy)]
pub(super) enum Prediction {
    Replay,
    Dormant,
    Anchor,
    Taylor,
    StagedTaylor,
}

struct Lane<'a> {
    storage: &'a mut Storage,
    layout: &'a Layout,
    current: bool,
    active: usize,
}

// Solver-side validation requests no output, so it need not return a
// state or coordinate array. None means exact drops, including signed
// zeros. Keep the native curvature order, including division last.
// Share the full step between both prediction modes.
#[inline(never)]
fn affine_step<T>(
    h: &Anchor,
    v: &Pins,
    prev: Option<&State>,
    output: impl FnOnce(State, Pins, Option<f64>) -> T,
) -> std::result::Result<T, u32> {
    let reverse = h.caps & REVERSE != 0;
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
        return Ok(output(state, dv, None));
    }
    if h.caps & JAC != JAC {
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
    Ok(output(state, dv, Some(remainder)))
}

impl MxHot {
    // Check cold coefficients once at publication. A residual miss may
    // retain a Newton reference, but cannot certify a new one.
    fn finite_tangent(&self) -> bool {
        let h = &self.anchor;
        if h.caps & JAC != JAC || h.layout > 3 {
            return false;
        }
        let n = cells(h.layout).len();
        h.radius.is_finite()
            && h.radius >= 0.
            && h.half_slope.is_finite()
            && h.half_slope >= 0.
            && h.vtm.is_finite()
            && h.vtm > 0.
            && h.budget.is_finite()
            && h.budget > 0.
            && h.state
                .iter()
                .chain(&h.f)
                .chain(&h.q)
                .chain(&h.jr[..n])
                .chain(&h.jq[..n])
                .all(|x| x.is_finite())
    }

    pub(super) fn clone_for_snapshot(&self) -> Self {
        Self {
            // All other ABI fields are plain numbers. The host Jacobian
            // slots, unlike the coefficients, belong to the live batch.
            anchor: Anchor {
                owned: 0,
                ..self.anchor
            },
            generation: self.generation,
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
        self.generation = 0;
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
        if STAMP {
            if self.last.valid && buffer.off < layout.lim[0].off && self.last.saved.is_none() {
                self.last.saved = Some(storage.values(residual_pair(layout)).into());
            }
        } else if buffer.off == layout.state[current].off || buffer.off == layout.solve[current].off
        {
            self.last = Published::default();
        }
    }

    // A failed identity proof still needs the native limiter and bypass
    // decision. Only report MX_MISS when native bypass must also miss.
    fn predict<const NEED_JAC: bool>(
        &mut self,
        lane: Lane<'_>,
        flags: u32,
        gmin: f64,
        pending_native: bool,
    ) -> std::result::Result<Prediction, u32> {
        let l = lane.layout;
        let current = lane.current as usize;
        let next = (!lane.current) as usize;
        let pins: &Compact = lane.storage.values(l.solve[next]).try_into().unwrap();
        let prev: Option<&State> = (flags & ENABLE_LIM != 0)
            .then(|| lane.storage.values(l.state[current]).try_into().unwrap());
        let last = &self.last;
        let compatible = || {
            last.valid
                && (!NEED_JAC || last.tangent)
                && last.gmin_bits == gmin.to_bits()
                && last.limiting == prev.is_some()
        };
        let committed: &Compact = lane.storage.values(l.solve[current]).try_into().unwrap();
        // Check a single voltage before comparing the entire compact solve.
        // Mutable access to committed history revokes the key in before_write.
        if pins[1].to_bits() == committed[1].to_bits()
            && compatible()
            && same_state(pins, committed)
            && self.dormant.as_ref().is_none_or(|d| d.age < MAX_AGE)
            && (!last.needs_validation || lane.finite(last))
        {
            return Ok(Prediction::Replay);
        }
        let h = &self.anchor;
        if h.layout > 3 || h.caps == 0 {
            return Err(0);
        }
        let has_jac = h.caps & JAC == JAC;
        if (!has_jac && (NEED_JAC || h.caps & FAST == 0))
            || h.gmin.to_bits() != gmin.to_bits()
            || !gmin.is_finite()
            // A validated publication already proved these state
            // words finite. Writes to committed history revoke the key.
            || (!(self.generation != 0 && last.valid && !last.needs_validation)
                && prev.is_some_and(|p| p.iter().any(|x| !x.is_finite())))
        {
            return Err(MX_MISS);
        }
        let v = if h.map == DISTINCT_LAYOUT_3 {
            let [d, g, s, b, dp, sp, bp, sb, db, ..] = *pins;
            [d, g, s, b, dp, sp, g, g, bp, sb, db]
        } else {
            h.map.map(|row| pins[row as usize])
        };
        // A native anchor has finite pins. For moved pins affine_step
        // checks every source-relative difference, including source motion.
        let reverse = h.caps & REVERSE != 0;
        let anchor = |storage: &mut Storage, state: &State| {
            if self.generation != 0 && has_jac || h.f.iter().chain(&h.q).all(|x| x.is_finite()) {
                storage.values_mut(l.state[next]).copy_from_slice(state);
                Ok(Prediction::Anchor)
            } else {
                Err(0)
            }
        };
        if v[1].to_bits() == h.v[1].to_bits()
            && same_state(&v, &h.v)
            && reverse == prev.is_some_and(|p| p[3] < 0.)
            && prev.is_none_or(|p| same_state(p, &h.state))
        {
            return anchor(lane.storage, &h.state);
        }
        // Borrow both arrays in place. Destructuring the owned result
        // makes another copy of the state and Taylor coordinates.
        let step = affine_step(h, &v, prev, |state, dv, remainder| (state, dv, remainder));
        let (state, dv, remainder) = step.as_ref().map_err(|&miss| miss)?;
        let Some(remainder) = *remainder else {
            return anchor(lane.storage, state);
        };
        if let Some(d) = &self.dormant
            && d.tolerance > 0.
            && compatible()
            && last.tangent
            && (!last.needs_validation || lane.finite(last))
            && d.permits(
                h,
                (
                    committed,
                    lane.storage.values(l.state[current]).try_into().unwrap(),
                ),
                pins,
                state,
                dv,
                remainder,
            )
        {
            lane.storage
                .values_mut(l.state[next])
                .copy_from_slice(state);
            return Ok(Prediction::Dormant);
        }

        // Unlimited hits borrow a zero limiter RHS. If a preceding native
        // lane can still fail, stage in this lane's unused RHS pair to
        // protect the committed F/Q replay key.
        let (target, hit) = if pending_native {
            (pair(l.lim), Prediction::StagedTaylor)
        } else {
            (residual_pair(l), Prediction::Taylor)
        };
        let dst = lane.storage.values_mut(target);
        match h.layout {
            0 => layout_0::taylor(h, dv, dst),
            1 => layout_1::taylor(h, dv, dst),
            2 => layout_2::taylor(h, dv, dst),
            _ => layout_3::taylor(h, dv, dst),
        }?;
        if !pending_native {
            // Direct publication displaced the old replay key. Revoke it
            // even if a later caller-supplied binding panics before commit.
            self.last.valid = false;
        }
        lane.storage
            .values_mut(l.state[next])
            .copy_from_slice(state);
        Ok(hit)
    }
}

// Compact F/Q buffers include the ground sentinel and are adjacent.
fn residual_pair(l: &Layout) -> StampBuffer {
    pair(l.residual)
}

fn pair([f, q]: [StampBuffer; 2]) -> StampBuffer {
    debug_assert_eq!(q.off, f.off + f.len * size_of::<f64>());
    StampBuffer {
        off: f.off,
        len: f.len + q.len,
    }
}

#[inline(always)]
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

impl Lane<'_> {
    // Defer validation of a native publication until it could be reused.
    // Native overwrite leaves inactive compact rows untouched.
    fn finite(&self, last: &Published) -> bool {
        let n = self.active;
        let fq = last
            .saved
            .as_deref()
            .unwrap_or_else(|| self.storage.values(residual_pair(self.layout)));
        let (f, q) = fq.split_at(12);
        self.storage
            .values(self.layout.solve[self.current as usize])
            .iter()
            .chain(
                self.storage
                    .values(self.layout.state[self.current as usize]),
            )
            .chain(&f[..n])
            .chain(&q[..n])
            .all(|v| v.is_finite())
    }
}

impl OsdiArena {
    fn affine_reference(&self) -> Option<&MxHot> {
        let Transient::BerkeleyBatch {
            reset_bypass: false,
            hot: Some(h),
            ..
        } = &self.transient
        else {
            return None;
        };
        // A direction change can forbid exact replay of the last solve
        // while still publishing a fresh unlimited tangent.
        (h.generation != 0
            && h.last.tangent
            && h.anchor.caps & JAC == JAC
            && h.last.gmin_bits == h.anchor.gmin.to_bits())
        .then_some(h)
    }

    /// Original unlimited SKY130 Newton reference for the current publication.
    /// Returns no key after a reset, limiter intervention or stale publication.
    /// A matching bypass bank can restore the key without a resident Jacobian.
    pub fn mx_hot_affine_anchor(&self) -> Option<MxAffineAnchor> {
        let hot = self.affine_reference()?;
        let h = &hot.anchor;
        Some(MxAffineAnchor {
            external: [h.v[0], h.v[1], h.v[2], h.v[3]],
            layout: h.layout,
            radius: h.radius,
            gmin: h.gmin,
            generation: hot.generation,
        })
    }

    /// Validate compact local voltages, including internal nodes, against
    /// this arena's saved generation. A hit permits applying the tangent
    /// to both F and Q. It neither publishes a stamp nor advances history.
    pub fn mx_hot_affine_hit(
        &self,
        generation: u64,
        pins: &[f64],
        gmin: f64,
        limiting: bool,
    ) -> bool {
        let Some(hot) = self.affine_reference() else {
            return false;
        };
        let h = &hot.anchor;
        if generation != hot.generation
            || gmin.to_bits() != h.gmin.to_bits()
            || pins.len() != self.active_nodes()
        {
            return false;
        }
        // The compact ground sentinel is outside the caller's active rows.
        let v = h
            .map
            .map(|row| pins.get(row as usize).copied().unwrap_or(0.));
        let prev: Option<&State> = limiting.then(|| self.state_values().try_into().unwrap());
        prev.is_none_or(|p| p.iter().all(|v| v.is_finite()))
            && affine_step(h, &v, prev, |_, _, _| ()).is_ok()
    }

    pub(super) fn mx_predict(
        &mut self,
        mode: EvalMode,
        flags: u32,
        gmin: f64,
        pending_native: bool,
    ) -> std::result::Result<Prediction, u32> {
        let active = self.active_nodes();
        let Transient::BerkeleyBatch { hot: Some(h), .. } = &mut self.transient else {
            return Err(0);
        };
        let lane = Lane {
            active,
            layout: &self.lib.models[self.id].layout,
            current: self.current,
            storage: &mut self.storage,
        };
        match mode {
            EvalMode::Residuals => h.predict::<false>(lane, flags, gmin, pending_native),
            EvalMode::Newton => h.predict::<true>(lane, flags, gmin, pending_native),
            _ => unreachable!(),
        }
    }

    pub(super) fn mx_record_native(&mut self, mode: EvalMode, flags: u32, gmin: f64, ret: u32) {
        let Transient::BerkeleyBatch { hot: Some(h), .. } = &mut self.transient else {
            unreachable!()
        };
        if h.anchor.caps & JAC != JAC {
            h.generation = 0;
        }
        if h.anchor.caps == 0 || ret & (EVAL_RET_FLAG_LIM | RET_CUTOFF) != 0 || !gmin.is_finite() {
            h.last = Published::default();
            return;
        }
        if mode == EvalMode::Newton && ret & RET_ANCHOR_HIT == 0 {
            h.generation = if ret & RET_JAC_RESIDENT != 0 && h.finite_tangent() {
                self.epoch
            } else {
                0
            };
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

    pub(super) fn mx_publish(
        &mut self,
        mode: EvalMode,
        flags: u32,
        out: Prediction,
        job_hits: Option<&mut [u64; 3]>,
    ) -> u32 {
        let Transient::BerkeleyBatch {
            hot: Some(h),
            jac_resident,
            bits,
            hits,
            ..
        } = &mut self.transient
        else {
            unreachable!()
        };
        let l = &self.lib.models[self.id].layout;
        let next = (!self.current) as usize;
        let anchor = &h.anchor;
        let last = &mut h.last;
        let event = match out {
            Prediction::Replay | Prediction::Dormant => {
                last.needs_validation = false;
                if let Some(saved) = last.saved.take() {
                    self.storage
                        .values_mut(residual_pair(l))
                        .copy_from_slice(&saved);
                }
                if let Some(d) = &mut h.dormant
                    && (matches!(out, Prediction::Dormant) || d.age != 0)
                {
                    d.age += 1;
                }
                RET_DORMANT_EXACT
            }
            Prediction::Anchor | Prediction::Taylor | Prediction::StagedTaylor => {
                let event = if matches!(out, Prediction::Anchor) {
                    reduce(
                        &anchor.map,
                        &anchor.f,
                        &anchor.q,
                        self.storage.values_mut(residual_pair(l)),
                    );
                    0
                } else {
                    if matches!(out, Prediction::StagedTaylor) {
                        let fq = residual_pair(l);
                        let scratch = pair(l.lim);
                        debug_assert_eq!(scratch.off, fq.off + fq.len * size_of::<f64>());
                        self.storage
                            .values_mut(StampBuffer {
                                off: fq.off,
                                len: fq.len + scratch.len,
                            })
                            .copy_within(fq.len.., 0);
                    }
                    job_hits.unwrap_or(hits)[0] += 1;
                    RET_TAYLOR
                };
                let limiting = flags & ENABLE_LIM != 0;
                *last = Published {
                    valid: !limiting
                        || (self.storage.values(l.state[self.current as usize])[3] < 0.)
                            == (self.storage.values(l.state[next])[3] < 0.),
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
                event
            }
        };
        // A residual hit preserves residency. A resident Newton hit only
        // reports it. Only a nonresident Newton hit must rebuild the slots.
        *bits = event
            | match mode {
                EvalMode::Residuals => u32::from(*jac_resident) * RET_JAC_RESIDENT,
                EvalMode::Newton => {
                    if !*jac_resident {
                        reload_jacobian(anchor, l, &mut self.storage);
                        *jac_resident = true;
                    }
                    RET_ANCHOR_HIT | RET_UNCHANGED_JAC | RET_JAC_RESIDENT
                }
                _ => unreachable!(),
            };
        let ret = *bits;
        if !matches!(out, Prediction::Replay) {
            self.commit_buffers();
        }
        ret
    }
}

fn reload_jacobian(anchor: &Anchor, l: &Layout, storage: &mut Storage) {
    for (target, src) in l.jac.into_iter().zip([&anchor.jr, &anchor.jq]) {
        let dst = storage.values_mut(target);
        dst.fill(0.);
        for (i, &(_, _, slot)) in cells(anchor.layout).iter().enumerate() {
            dst[slot] = 0.0 + src[i];
        }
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
