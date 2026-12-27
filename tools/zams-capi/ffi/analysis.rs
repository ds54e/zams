//! ABI 2. C callers own all input storage until the call (and its scoped
//! workers) returns. See zams.h for alignment, array and callback contracts.
use super::{
    call, guard, session_output, status, string, valid, AnalysisKind, Handles, ZamsResult,
    ZamsSession, INVALID_ARG, OK, PANIC, RESULTS,
};
use crate::{
    invalid, reports,
    transient::{Clause, Noise, Snapshot, Trace},
    Result,
};
use std::ffi::{c_char, c_void};
use std::mem::size_of;
use std::ptr;

use zams_api::AmsError;
use zams_solve::{
    adjoint::danskin_mpp::{LimitState, MppConfig},
    delta_eco::{Block, Device, MerkleNetlist, Port},
    mfmc::{Evaluation, MfmcConfig},
    Node, PulseWaveform, Source, GROUND,
};

#[repr(C)]
pub struct ZamsNoise {
    struct_size: usize,
    noise_fmax: f64,
    noise_seed: u64,
    noise_scale: f64,
    noise_flicker: u32,
}

#[repr(C)]
pub struct ZamsWatch {
    struct_size: usize,
    probe: *const c_char,
    kind: u32,
    rising: u32,
    level: f64,
    after_t: f64,
    deadline: f64,
    band: f64,
    hold_duration: f64,
}

#[repr(C)]
pub struct ZamsEdit {
    name: *const c_char,
    value: f64,
}

#[repr(C)]
pub struct ZamsMfmc {
    struct_size: usize,
    seed: u64,
    n_pilot: usize,
    budget: f64,
    rho_min: f64,
    sigma: *const f64,
    dimension: usize,
    tiers: u32,
    threads: u32,
}

#[repr(C)]
pub struct ZamsMpp {
    struct_size: usize,
    design: *const f64,
    design_len: usize,
    dimension: usize,
    start_radius: f64,
    delta_beta_tol: f64,
    threads: u32,
}

#[repr(C)]
pub struct ZamsGraph {
    struct_size: usize,
    nodes: *const usize,
    block_count: usize,
    devices: *const ZamsDevice,
    device_count: usize,
    ports: *const ZamsPort,
    port_count: usize,
}

#[repr(C)]
pub struct ZamsDevice {
    block: usize,
    p: usize,
    n: usize,
    kind: u32,
    values: [f64; 7],
}

#[repr(C)]
pub struct ZamsPort {
    from_block: usize,
    from_node: usize,
    to_block: usize,
    to_node: usize,
    value: f64,
    reciprocal: u32,
}

const ZAMS_GROUND: usize = usize::MAX;
const _: () = assert!(ZAMS_GROUND == GROUND.0);

#[cfg(target_pointer_width = "64")]
const _: () = {
    assert!(size_of::<ZamsNoise>() == 40);
    assert!(size_of::<ZamsWatch>() == 64);
    assert!(size_of::<ZamsEdit>() == 16);
    assert!(size_of::<ZamsMfmc>() == 64);
    assert!(size_of::<ZamsMpp>() == 56);
    assert!(size_of::<ZamsGraph>() == 56);
    assert!(size_of::<ZamsDevice>() == 88);
    assert!(size_of::<ZamsPort>() == 48);
};

#[no_mangle]
pub extern "C" fn zams_ground() -> usize {
    GROUND.0
}

#[no_mangle]
pub extern "C" fn zams_abi_sizeof(kind: u32) -> usize {
    match kind {
        1 => size_of::<ZamsNoise>(),
        2 => size_of::<ZamsWatch>(),
        3 => size_of::<ZamsEdit>(),
        4 => size_of::<ZamsMfmc>(),
        5 => size_of::<ZamsMpp>(),
        6 => size_of::<ZamsGraph>(),
        7 => size_of::<ZamsDevice>(),
        8 => size_of::<ZamsPort>(),
        _ => 0,
    }
}

// Read only the size prefix until the caller's layout has been checked.
// SAFETY: T is one of the C configurations with a leading size_t.
unsafe fn config<'a, T>(p: *const T) -> Result<&'a T> {
    if !valid(p) || unsafe { p.cast::<usize>().read() } != size_of::<T>() {
        return Err(invalid("missing configuration or wrong struct_size"));
    }
    Ok(unsafe { &*p })
}

// SAFETY: p points to n initialized, contiguous elements throughout the call.
// The bound is applied before constructing any slice or allocating storage.
pub(crate) unsafe fn array<'a, T>(p: *const T, n: usize, max: usize) -> Result<&'a [T]> {
    if n == 0 {
        return Ok(&[]);
    }
    if n > max || !valid(p) {
        return Err(invalid("missing array or excessive element count"));
    }
    Ok(unsafe { std::slice::from_raw_parts(p, n) })
}

fn workers(count: u32) -> Result<usize> {
    if !(1..=20).contains(&count) {
        return Err(invalid("expected 1..20 workers"));
    }
    Ok(count as usize)
}

unsafe fn noise(p: *const ZamsNoise) -> Result<Option<Noise>> {
    if p.is_null() {
        return Ok(None);
    }
    let cfg = unsafe { config(p)? };
    if cfg.noise_flicker > 1 {
        return Err(invalid("noise_flicker must be 0 or 1"));
    }
    Ok(Some(Noise {
        fmax: cfg.noise_fmax,
        seed: cfg.noise_seed,
        scale: cfg.noise_scale,
        flicker: cfg.noise_flicker == 1,
    }))
}

unsafe fn watch<'a>(p: *const ZamsWatch) -> Result<(&'a str, Clause)> {
    let c = unsafe { config(p)? };
    let probe = unsafe { string(c.probe)? };
    // Unused fields must be zero. This also rejects NaNs in inactive fields.
    let clause = match c.kind {
        1 if c.rising == 0 && c.deadline == 0. && c.band == 0. && c.hold_duration == 0. => {
            Clause::NoRailCollapse {
                min_voltage: c.level,
                after_t: c.after_t,
            }
        }
        2 if c.rising <= 1 && c.after_t == 0. && c.band == 0. && c.hold_duration == 0. => {
            Clause::MustCrossBy {
                threshold: c.level,
                rising: c.rising == 1,
                deadline: c.deadline,
            }
        }
        3 if c.rising == 0 && c.after_t == 0. => Clause::SettleWithinBy {
            target: c.level,
            band: c.band,
            hold_duration: c.hold_duration,
            deadline: c.deadline,
        },
        _ => return Err(invalid("invalid watch kind, direction or unused fields")),
    };
    Ok((probe, clause))
}

impl ZamsResult {
    fn trace(trace: Trace) -> Result<Self> {
        Self::from_columns(trace.columns, Some(trace.report))
    }
    fn report(report: String) -> Result<Self> {
        Self::from_columns(vec![], Some(report))
    }
}

/// # Safety
/// A non-null result must be live until the returned JSON is no longer used.
#[no_mangle]
pub unsafe extern "C" fn zams_result_json(result: *const ZamsResult) -> *const c_char {
    guard(ptr::null(), || {
        let Some(result) = RESULTS.get(result.addr()) else {
            return ptr::null();
        };
        result.report.as_ref().map_or(ptr::null(), |s| s.as_ptr())
    })
}

static SNAPSHOTS: Handles<Snapshot> = Handles::new();

// SAFETY: the array and each terminated name must remain readable for 'a.
unsafe fn parameter_edits<'a>(edits: *const ZamsEdit, count: usize) -> Result<Vec<(&'a str, f64)>> {
    unsafe {
        array(edits, count, 1024)?
            .iter()
            .map(|e| Ok((string(e.name)?, e.value)))
            .collect()
    }
}

/// # Safety
/// Supply an exclusive session and a readable array of named edits.
#[no_mangle]
pub unsafe extern "C" fn zams_session_patch_params(
    session: *mut ZamsSession,
    edits: *const ZamsEdit,
    count: usize,
) -> i32 {
    guard(PANIC, || unsafe {
        call(session, |s| s.patch_params(&parameter_edits(edits, count)?))
    })
}

/// # Safety
/// Supply an exclusive session, optional readable transient noise settings,
/// and a disjoint writable result slot.
#[no_mangle]
pub unsafe extern "C" fn zams_session_eval(
    session: *mut ZamsSession,
    analysis: u32,
    verify_cold: u32,
    settings: *const ZamsNoise,
    out: *mut *mut ZamsResult,
) -> i32 {
    unsafe {
        session_output(session, out, |s| {
            let kind = match analysis {
                1 => AnalysisKind::Op,
                2 => AnalysisKind::Dc,
                3 => AnalysisKind::Ac,
                4 => AnalysisKind::Tran,
                5 => AnalysisKind::Sp,
                6 => AnalysisKind::Noise,
                _ => return Err(invalid("unknown analysis")),
            };
            if verify_cold > 1 {
                return Err(invalid("verify_cold must be 0 or 1"));
            }
            let verify = verify_cold == 1;
            if settings.is_null() {
                ZamsResult::new(s, kind, verify)?.register()
            } else if kind == AnalysisKind::Tran {
                let noise = noise(settings)?.ok_or_else(|| invalid("missing transient noise"))?;
                ZamsResult::trace(s.eval_tran_noise(noise, verify)?)?.register()
            } else {
                Err(invalid("transient noise requires a transient analysis"))
            }
        })
    }
}

/// # Safety
/// Supply an exclusive session, optional noise, an array of element names
/// and a disjoint writable ID. Names are borrowed only during this call.
#[no_mangle]
pub unsafe extern "C" fn zams_session_snapshot(
    session: *mut ZamsSession,
    t_fork: f64,
    editable: *const *const c_char,
    count: usize,
    settings: *const ZamsNoise,
    out: *mut u64,
) -> i32 {
    unsafe {
        session_output(session, out, |s| {
            let names = array(editable, count, 1024)?
                .iter()
                .map(|&name| string(name))
                .collect::<Result<Vec<_>>>()?;
            let mark = s.transient()?.snapshot(t_fork, &names, noise(settings)?)?;
            Ok(SNAPSHOTS.insert(mark)? as u64)
        })
    }
}

#[no_mangle]
pub extern "C" fn zams_snapshot_free(id: u64) -> i32 {
    guard(PANIC, || {
        usize::try_from(id).map_or(INVALID_ARG, |key| SNAPSHOTS.release(key))
    })
}

/// # Safety
/// Supply an exclusive session, readable noise and disjoint writable result.
#[no_mangle]
pub unsafe extern "C" fn zams_session_run_tran_noise(
    session: *mut ZamsSession,
    settings: *const ZamsNoise,
    out: *mut *mut ZamsResult,
) -> i32 {
    unsafe {
        session_output(session, out, |s| {
            let noise = noise(settings)?.ok_or_else(|| invalid("missing transient noise"))?;
            ZamsResult::trace(s.eval_tran_noise(noise, false)?)?.register()
        })
    }
}

/// # Safety
/// Supply an exclusive session, readable watch, optional noise and disjoint result.
#[no_mangle]
pub unsafe extern "C" fn zams_session_run_watch(
    session: *mut ZamsSession,
    predicate: *const ZamsWatch,
    settings: *const ZamsNoise,
    out: *mut *mut ZamsResult,
) -> i32 {
    unsafe {
        session_output(session, out, |s| {
            let spec = watch(predicate)?;
            ZamsResult::trace(s.transient()?.run(noise(settings)?, Some(spec))?)?.register()
        })
    }
}

// SAFETY: out and the caller's error buffer are writable and disjoint.
// The guard covers error rendering as well as solving, including callbacks.
unsafe fn report_call(
    out: *mut *mut ZamsResult,
    error: *mut c_char,
    capacity: usize,
    run: impl FnOnce() -> Result<ZamsResult>,
) -> i32 {
    if valid(out) {
        unsafe { out.write(ptr::null_mut()) };
    }
    if error.is_null() || capacity == 0 || capacity > isize::MAX as usize {
        return INVALID_ARG;
    }
    unsafe { error.write(0) };
    let write = |message: &str| {
        let n = message.floor_char_boundary(capacity - 1);
        unsafe {
            ptr::copy_nonoverlapping(message.as_ptr(), error.cast(), n);
            error.add(n).write(0);
        }
    };
    let rc = guard(PANIC, || {
        if !valid(out) {
            write("missing result output");
            return INVALID_ARG;
        }
        match run().and_then(ZamsResult::register) {
            Ok(result) => {
                unsafe { out.write(result) };
                OK
            }
            Err(e) => {
                write(&e.to_string().replace('\0', "\\0"));
                status(&e)
            }
        }
    });
    if rc == PANIC {
        write("internal panic");
    }
    rc
}

/// # Safety
/// Supply counted edits, an optional watch, a disjoint writable result and
/// a private error buffer. No pointer is retained across calls.
#[no_mangle]
pub unsafe extern "C" fn zams_snapshot_fork(
    id: u64,
    edits: *const ZamsEdit,
    count: usize,
    predicate: *const ZamsWatch,
    out: *mut *mut ZamsResult,
    error: *mut c_char,
    capacity: usize,
) -> i32 {
    unsafe {
        report_call(out, error, capacity, || {
            let snapshot = usize::try_from(id)
                .ok()
                .and_then(|key| SNAPSHOTS.get(key))
                .ok_or_else(|| invalid("invalid or closed snapshot"))?;
            let edits = parameter_edits(edits, count)?;
            let spec = if predicate.is_null() {
                None
            } else {
                Some(watch(predicate)?)
            };
            ZamsResult::trace(snapshot.fork(&edits, spec)?)
        })
    }
}

// SAFETY: the C contract requires callbacks and user data to be safe for
// simultaneous calls when threads > 1. This pointer never outlives the call.
struct Context(*mut c_void);
unsafe impl Sync for Context {}
impl Context {
    fn ptr(&self) -> *mut c_void {
        self.0
    }
}

type Measure = unsafe extern "C" fn(
    user: *mut c_void,
    tier: u32,
    sample: u64,
    x: *const f64,
    n: usize,
    value: *mut f64,
    cost: *mut f64,
) -> i32;

type Margin = unsafe extern "C" fn(
    user: *mut c_void,
    u: *const f64,
    nu: usize,
    p: *const f64,
    np: usize,
    g: *mut f64,
    grad_u: *mut f64,
    grad_p: *mut f64,
) -> i32;

/// # Safety
/// Supply readable settings and arrays, a callback and user data valid for
/// all workers, and disjoint output storage. Callbacks may not unwind.
#[no_mangle]
pub unsafe extern "C" fn zams_mfmc(
    settings: *const ZamsMfmc,
    measure: Option<Measure>,
    user: *mut c_void,
    out: *mut *mut ZamsResult,
    error: *mut c_char,
    capacity: usize,
) -> i32 {
    let context = Context(user);
    unsafe {
        report_call(out, error, capacity, || {
            let c = config(settings)?;
            let measure = measure.ok_or_else(|| invalid("missing MFMC callback"))?;
            let sigma = array(c.sigma, c.dimension, 4096)?;
            let cfg = MfmcConfig {
                seed: c.seed,
                n_pilot: c.n_pilot,
                budget: c.budget,
                rho_min: c.rho_min,
                workers: workers(c.threads)?,
            };
            let report = reports::mfmc(cfg, c.tiers as usize, sigma, |tier, id, x| {
                let (mut value, mut cost) = (f64::NAN, f64::NAN);
                if measure(
                    context.ptr(),
                    tier as u32,
                    id,
                    x.as_ptr(),
                    x.len(),
                    &mut value,
                    &mut cost,
                ) != 0
                {
                    return Err(AmsError::ProtocolViolation(
                        "measurement callback failed".into(),
                    ));
                }
                Ok(Evaluation { value, cost })
            })?;
            ZamsResult::report(report)
        })
    }
}

/// # Safety
/// As for zams_mfmc. The callback must fill both gradients completely.
#[no_mangle]
pub unsafe extern "C" fn zams_danskin_mpp(
    settings: *const ZamsMpp,
    margin: Option<Margin>,
    user: *mut c_void,
    out: *mut *mut ZamsResult,
    error: *mut c_char,
    capacity: usize,
) -> i32 {
    let context = Context(user);
    unsafe {
        report_call(out, error, capacity, || {
            let c = config(settings)?;
            let margin = margin.ok_or_else(|| invalid("missing MPP callback"))?;
            let p = array(c.design, c.design_len, 4096)?;
            let cfg = MppConfig {
                start_radius: c.start_radius,
                delta_beta_tol: c.delta_beta_tol,
                workers: workers(c.threads)?,
                ..Default::default()
            };
            let report = reports::mpp(cfg, c.dimension, p, |u, p| {
                let mut state = LimitState {
                    g: f64::NAN,
                    grad_u: vec![f64::NAN; u.len()],
                    grad_p: vec![f64::NAN; p.len()],
                };
                if margin(
                    context.ptr(),
                    u.as_ptr(),
                    u.len(),
                    p.as_ptr(),
                    p.len(),
                    &mut state.g,
                    state.grad_u.as_mut_ptr(),
                    state.grad_p.as_mut_ptr(),
                ) != 0
                {
                    return Err(AmsError::ProtocolViolation("margin callback failed".into()));
                }
                Ok(state)
            })?;
            ZamsResult::report(report)
        })
    }
}

impl ZamsDevice {
    fn device(&self, nodes: usize) -> Result<Device> {
        let valid = |n| n == ZAMS_GROUND || n < nodes;
        let [v, second, delay, rise, fall, width, period] = self.values;
        let used = match self.kind {
            3 => 2,
            6 | 7 => 7,
            _ => 1,
        };
        if !valid(self.p)
            || !valid(self.n)
            || self.p == self.n
            || self.values.iter().any(|v| !v.is_finite())
            || self.values[used..].iter().any(|v| *v != 0.)
        {
            return Err(invalid("invalid device terminals or values"));
        }
        let (p, n) = (Node(self.p), Node(self.n));
        Ok(match self.kind {
            1 if v > 0. && v.recip().is_finite() => Device::Resistor(p, n, v),
            2 if v > 0. => Device::Capacitor(p, n, v),
            3 if v > 0. && second > 0. => Device::Diode(p, n, v, second),
            4 => Device::Current(p, n, Source::Dc(v)),
            5 => Device::Voltage(p, n, Source::Dc(v)),
            6 | 7
                if delay >= 0.
                    && rise > 0.
                    && fall > 0.
                    && width >= 0.
                    && period >= rise + fall + width =>
            {
                let s = Source::Pulse(PulseWaveform {
                    lo: v,
                    hi: second,
                    delay,
                    rise,
                    fall,
                    width,
                    period,
                });
                if self.kind == 6 {
                    Device::Current(p, n, s)
                } else {
                    Device::Voltage(p, n, s)
                }
            }
            _ => return Err(invalid("invalid device kind or parameters")),
        })
    }
}

impl ZamsGraph {
    // SAFETY: the caller supplies readable, counted arrays for the call.
    unsafe fn build(&self, steps: usize) -> Result<(MerkleNetlist, &[usize])> {
        // Bound both the joined system and all time-indexed allocations
        // (including source resampling and reciprocal boundary histories).
        const MAX_ROWS: usize = 2048;
        const MAX_ITEMS: usize = 16384;
        let too_large = || invalid("ECO graph or graph × grid exceeds size limit");
        if self.block_count == 0 {
            return Err(invalid("empty ECO graph"));
        }
        let nodes = unsafe { array(self.nodes, self.block_count, MAX_ROWS)? };
        let mut rows = 0usize;
        for &n in nodes {
            if n == 0 || n > MAX_ROWS - rows {
                return Err(too_large());
            }
            rows += n;
        }
        let total = rows
            .checked_add(self.block_count)
            .and_then(|n| n.checked_add(self.device_count))
            .and_then(|n| n.checked_add(self.port_count))
            .ok_or_else(too_large)?;
        if total > MAX_ITEMS || total > 2_000_000 / (steps + 1) {
            return Err(too_large());
        }
        let devices = unsafe { array(self.devices, self.device_count, MAX_ITEMS)? };
        let links = unsafe { array(self.ports, self.port_count, MAX_ITEMS)? };
        if rows + devices.iter().filter(|d| matches!(d.kind, 5 | 7)).count() > MAX_ROWS {
            return Err(too_large());
        }
        let mut blocks: Vec<_> = nodes
            .iter()
            .map(|&nodes| Block {
                nodes,
                devices: vec![],
            })
            .collect();
        for d in devices {
            let block = blocks
                .get_mut(d.block)
                .ok_or_else(|| invalid("unknown device block"))?;
            block.devices.push(d.device(block.nodes)?);
        }
        let mut ports = Vec::with_capacity(links.len());
        for p in links {
            let a = (p.from_block, Node(p.from_node));
            let b = (p.to_block, Node(p.to_node));
            ports.push(match p.reciprocal {
                0 => Port::directed(a, b, p.value),
                1 => Port::bidirectional(a, b, p.value),
                _ => return Err(invalid("reciprocal must be 0 or 1")),
            });
        }
        let graph = MerkleNetlist::new(blocks, ports).map_err(|e| invalid(e.to_string()))?;
        Ok((graph, nodes))
    }
}

/// # Safety
/// Both graphs and their counted arrays must remain readable for the call.
/// Supply a disjoint result slot and private writable error buffer.
#[no_mangle]
pub unsafe extern "C" fn zams_delta_eco(
    original: *const ZamsGraph,
    edited: *const ZamsGraph,
    step_s: f64,
    steps: usize,
    threads: u32,
    out: *mut *mut ZamsResult,
    error: *mut c_char,
    capacity: usize,
) -> i32 {
    unsafe {
        report_call(out, error, capacity, || {
            let workers = workers(threads)?;
            if !(1..=1_000_000).contains(&steps)
                || !step_s.is_finite()
                || step_s <= 0.
                || !(step_s * steps as f64).is_finite()
            {
                return Err(invalid("invalid ECO grid"));
            }
            let (base, _) = config(original)?.build(steps)?;
            let (new, nodes) = config(edited)?.build(steps)?;
            ZamsResult::report(reports::delta(base, new, nodes, step_s, steps, workers)?)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::ffi::CStr;

    #[test]
    fn report_errors_clear_outputs_and_respect_utf8_boundaries() {
        let mut out = ptr::dangling_mut();
        let mut error = [1; 16];
        // SAFETY: private, disjoint slots with explicit capacities.
        unsafe {
            let rc = report_call(&mut out, error.as_mut_ptr(), error.len(), || panic!("test"));
            assert_eq!(rc, PANIC);
            assert!(out.is_null());
            assert_eq!(CStr::from_ptr(error.as_ptr()), c"internal panic");
            let rc = report_call(&mut out, error.as_mut_ptr(), 3, || Err(invalid("aé")));
            assert_eq!(rc, INVALID_ARG);
            assert_eq!(CStr::from_ptr(error.as_ptr()), c"a");
            assert_eq!(error[3], b'e' as c_char);
        }
    }

    #[test]
    fn wrong_layout_is_rejected_before_reading_any_other_field() {
        // SAFETY: only the size prefix is readable. A mismatch must short-circuit.
        let prefix: usize = size_of::<ZamsWatch>() - 1;
        let p = (&prefix as *const usize).cast::<ZamsWatch>();
        assert!(unsafe { config(p) }.is_err());
    }
}
