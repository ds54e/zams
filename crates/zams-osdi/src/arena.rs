#[path = "bsim4.rs"]
mod bsim4;
mod events;
mod induced;
pub(crate) mod opvars;

#[path = "certification.rs"]
mod certification;
pub use certification::QualificationCache;

#[path = "qualification.rs"]
mod qualification;

use crate::abi::*;
use crate::library::{Accept, FlowResidual, JacobianSource, Model, Parameter, invalid};
use crate::{OsdiError, OsdiInitErrorReport, OsdiLibrary, PurityReport, Result, ScatterMap};
use std::collections::{HashMap, HashSet};
use std::ffi::{CStr, CString, c_char};
use std::mem::MaybeUninit;
use std::ptr::{self, NonNull};
use std::sync::{Arc, Mutex, OnceLock, Weak};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ParamScope {
    Model,
    Instance,
}

/// Analysis that produced a saved solution, including the initial row.
#[derive(Clone, Copy, Debug)]
pub enum SavedBias {
    Dc,
    Tran(f64),
}

impl From<f64> for SavedBias {
    fn from(time: f64) -> Self {
        Self::Tran(time)
    }
}

/// Only the creating arena can import an image. Clones share full images
/// and copy the fixed-size limiter history of stateless Berkeley devices.
#[derive(Clone, Debug)]
pub struct OsdiStateSnapshot(Snapshot);

#[derive(Clone, Debug)]
enum Snapshot {
    Shared(Arc<(Arc<()>, StateImage)>),
    Limiter(Box<LimiterImage>),
}

// One allocation and no reference-count traffic when refreshing a reusable
// limiter bank. The host stamp and its generation only live in the arena.
#[derive(Clone, Debug)]
struct LimiterImage {
    owner: Arc<()>,
    epoch: u64,
    state_epoch: u64,
    values: [f64; 12],
}

/// Arena-local Berkeley Taylor references, independent of limiter history.
pub struct OsdiBypassSnapshot {
    owner: Arc<()>,
    offset: usize,
    words: usize,
    reset_bypass: bool,
    bits: u32,
    reference: Vec<u64>,
    hot: Option<Box<mx_hot::Snapshot>>,
}

#[derive(Default, Debug)]
struct StateImage {
    events: Option<Arc<events::History>>,
    pending: Option<Box<(StepInfo, Vec<f64>)>>,
    epoch: u64,
    state_epoch: u64,
    inst_bytes: Vec<MaybeUninit<u8>>,
    state_values: Vec<f64>,
    prev_solve: Vec<f64>,
}

pub(crate) fn same_state(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}

impl OsdiStateSnapshot {
    fn owner(&self) -> &Arc<()> {
        match &self.0 {
            Snapshot::Shared(image) => &image.0,
            Snapshot::Limiter(image) => &image.owner,
        }
    }

    fn full(&self) -> Option<&StateImage> {
        match &self.0 {
            Snapshot::Shared(image) => Some(&image.1),
            Snapshot::Limiter(_) => None,
        }
    }

    fn state_epoch(&self) -> u64 {
        match &self.0 {
            Snapshot::Shared(image) => image.1.state_epoch,
            Snapshot::Limiter(image) => image.state_epoch,
        }
    }

    /// Unique native evaluation in this arena. Restoring a branch also
    /// restores its epoch, while future evaluations receive fresh epochs.
    pub fn epoch(&self) -> u64 {
        match &self.0 {
            Snapshot::Shared(image) => image.1.epoch,
            Snapshot::Limiter(image) => image.epoch,
        }
    }

    /// Empty for stateless instances. Otherwise padding may be uninitialized
    /// and declared pointer slots are zeroed.
    pub fn inst_bytes(&self) -> &[MaybeUninit<u8>] {
        self.full().map_or(&[], |image| &image.inst_bytes)
    }

    pub fn state_values(&self) -> &[f64] {
        match &self.0 {
            Snapshot::Shared(image) => &image.1.state_values,
            Snapshot::Limiter(image) => &image.values,
        }
    }

    pub fn prev_solve(&self) -> &[f64] {
        self.full().map_or(&[], |image| &image.prev_solve)
    }
}

// MXBYPAS1 stores only initialized, pointer-free numbers. Neither ABI
// padding, Jacobian residency nor process-local epoch numbers are portable.
struct MxReader<'a>(&'a [u8]);

impl MxReader<'_> {
    fn bytes<const N: usize>(&mut self) -> Option<[u8; N]> {
        self.0.split_off(..N)?.try_into().ok()
    }

    fn flag(&mut self) -> Option<bool> {
        match self.bytes()? {
            [0] => Some(false),
            [1] => Some(true),
            _ => None,
        }
    }

    fn finite(&mut self) -> Option<f64> {
        let v = f64::from_le_bytes(self.bytes()?);
        v.is_finite().then_some(v)
    }

    fn array<const N: usize>(&mut self) -> Option<[f64; N]> {
        let mut values = [0.; N];
        for v in &mut values {
            *v = self.finite()?;
        }
        Some(values)
    }
}

fn mx_floats(out: &mut Vec<u8>, values: &[f64]) {
    for value in values {
        out.extend(value.to_le_bytes());
    }
}

impl MxHot {
    fn encode_disk(&self, out: &mut Vec<u8>) {
        let h = self;
        out.extend([h.caps, h.layout, h.sign as u8]);
        out.extend(h.map);
        mx_floats(out, &[h.gmin, h.radius, h.half_slope, h.vtm, h.budget]);
        for values in [&h.v[..], &h.dv, &h.state, &h.f, &h.q, &h.jr, &h.jq] {
            mx_floats(out, values);
        }
    }

    fn decode_disk(r: &mut MxReader, arena: &OsdiArena, reference: &[u64]) -> Option<Self> {
        let [caps, layout, sign] = r.bytes()?;
        let map = r.bytes()?;
        let [gmin, radius, half_slope, vtm, budget] = r.array()?;
        let anchor = Self {
            caps,
            layout,
            sign: sign as i8,
            map,
            owned: 0,
            gmin,
            radius,
            half_slope,
            vtm,
            budget,
            v: r.array()?,
            dv: r.array()?,
            state: r.array()?,
            f: r.array()?,
            q: r.array()?,
            jr: r.array()?,
            jq: r.array()?,
        };
        const JAC: u8 = (CALC_RESIST_JACOBIAN | CALC_REACT_JACOBIAN) as u8;
        const REVERSE: u8 = 1;
        const FAST: u8 = 2;
        const TABLE: u8 = 16;
        if layout > 3
            || caps & !(REVERSE | FAST | JAC | TABLE) != 0
            || (caps & JAC != 0 && caps & JAC != JAC)
            || radius < 0.
            || gmin < 0.
            || map.iter().any(|&i| i > 11)
        {
            return None;
        }
        if caps != 0 {
            // A revoked mirror may still hold old coefficients. Only an
            // active one can select a Taylor kernel or index compact pins.
            let mapping = arena
                .scatter
                .node_mapping
                .iter()
                .map(|&i| if i == GROUND { arena.active_nodes } else { i });
            let expected_layout = u8::from(map[4] != map[0]) | (u8::from(map[5] != map[2]) << 1);
            if !matches!(anchor.sign, -1 | 1)
                || layout != expected_layout
                || !map.into_iter().map(u32::from).eq(mapping)
            {
                return None;
            }
        }

        // The Berkeley V2 Reference in bsim4_ecl_osdi.c stores valid,
        // caps and gmin followed by the bias, voltage drops and history.
        // A live V1 mirror must describe that same Taylor point.
        if caps != 0 {
            let point = [1., f64::from(caps), gmin]
                .into_iter()
                .chain(anchor.v)
                .chain(anchor.dv)
                .chain(anchor.state);
            if !point
                .map(f64::to_bits)
                .eq(reference.get(..36)?.iter().copied())
            {
                return None;
            }
        }
        Some(anchor)
    }
}

impl OsdiArena {
    /// Append one lane, including an explicit cold marker before the first batch.
    pub fn encode_mx_bypass(&self, out: &mut Vec<u8>) {
        out.extend((self.lib.bypass_offset as u64).to_le_bytes());
        out.extend((self.lib.bypass_words as u64).to_le_bytes());
        let Some(bank) = self.capture_bypass().filter(|b| !b.reset_bypass) else {
            out.push(0);
            return;
        };
        out.push(1);
        out.extend(bank.bits.to_le_bytes());
        for bits in bank.reference {
            out.extend(bits.to_le_bytes());
        }
        out.push(bank.hot.is_some() as u8);
        if let Some(hot) = bank.hot {
            hot.encode(out);
        }
    }

    /// Bind a checked disk lane to this destination without changing live state.
    pub fn decode_mx_bypass(&self, bytes: &[u8]) -> Option<OsdiBypassSnapshot> {
        let mut r = MxReader(bytes);
        let offset = self.lib.bypass_offset;
        let words = self.lib.bypass_words;
        if !self.has_mx_bypass_layout()
            || u64::from_le_bytes(r.bytes()?) != offset as u64
            || u64::from_le_bytes(r.bytes()?) != words as u64
        {
            return None;
        }
        let reset_bypass = !r.flag()?;
        let mut bits = 0;
        let mut reference = Vec::new();
        let mut hot = None;
        if !reset_bypass {
            bits = u32::from_le_bytes(r.bytes()?);
            const ALLOWED: u32 = EVAL_RET_FLAG_LIM
                | RET_TAYLOR
                | RET_CUTOFF
                | RET_TABLE
                | RET_ANCHOR_HIT
                | RET_UNCHANGED_JAC
                | RET_JAC_RESIDENT
                | RET_DORMANT_EXACT;
            if bits & !ALLOWED != 0 || words > r.0.len() / 8 {
                return None;
            }
            for _ in 0..words {
                reference.push(r.finite()?.to_bits());
            }
            if r.flag()? {
                if !self.lib.mx_hot {
                    return None;
                }
                hot = Some(Box::new(mx_hot::Snapshot::decode(
                    &mut r, self, &reference,
                )?));
            }
        }
        if !r.0.is_empty() {
            return None;
        }
        Some(OsdiBypassSnapshot {
            owner: self.owner.get_or_init(Default::default).clone(),
            offset,
            words,
            reset_bypass,
            bits,
            reference,
            hot,
        })
    }
}

/// The output borrows scratch until the next mutable arena operation. Residuals
/// use compact local rows and Jacobians use descriptor slots (duplicates accumulate).
/// Both Jacobian slices are empty after [`OsdiArena::eval_residuals_with_gmin`].
#[derive(Debug)]
pub struct InstanceEvalOutput<'a> {
    pub scatter: &'a ScatterMap,
    pub f: &'a [f64],
    pub q: &'a [f64],
    pub jr: &'a [f64],
    pub jq: &'a [f64],
    pub lim_rhs_resist: &'a [f64],
    pub lim_rhs_react: &'a [f64],
    pub limited: bool,
    pub bound_step: Option<f64>,
}

/// Requested outputs for a solver stamp with compact row bindings.
#[derive(Clone, Copy, Debug)]
pub enum MappedStamp {
    Residual,
    Newton,
    /// Transient Newton with the same coefficient and chord behavior as
    /// [`OsdiArena::eval_transient_stamp`].
    Transient(f64),
}

// Keep the three output shapes exhaustively matchable by scalar callers.
// The second field selects a batch implementation, not a new output shape.
type BatchStamp = (MappedStamp, bool);

impl From<MappedStamp> for BatchStamp {
    fn from(stamp: MappedStamp) -> Self {
        (stamp, false)
    }
}

impl MappedStamp {
    /// Request direct SKY130 currents on eligible Berkeley BSIM4 lanes.
    /// Charge and limiter history retain their ordinary residual rounding.
    #[allow(non_upper_case_globals)]
    pub const FastResidual: BatchStamp = (Self::Residual, true);

    /// Residual mode shared by the solver and its numerical policy record.
    pub fn fast_residual_enabled(reduced_newton: bool) -> bool {
        OsdiArenaConfig::auto(reduced_newton).fast_residual
    }
}

/// Which compatible instances may share a callback.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum BatchPolicy {
    Scalar,
    #[default]
    Berkeley,
    Native,
}

/// Immutable per-instance execution choices. A scalar lane can request
/// exactly the same residual arithmetic as a grouped Berkeley lane.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OsdiArenaConfig {
    pub batch: BatchPolicy,
    pub fast_residual: bool,
}

impl OsdiArenaConfig {
    pub const fn auto(reduced_newton: bool) -> Self {
        Self {
            batch: BatchPolicy::Berkeley,
            fast_residual: reduced_newton,
        }
    }
}

#[derive(Clone, Copy, PartialEq)]
enum PspStamp {
    Ordinary,
    Combined,
    // The induced noise transfer needs G alone, never G + k*C.
    Clocked,
}

#[derive(Clone, Copy, PartialEq)]
enum EvalMode {
    Full,
    NoiseSources,
    Newton,
    Combined(f64),
    StaticNewton,
    Residuals,
    DynamicResiduals,
}

impl EvalMode {
    fn native_flags(self, flags: u32) -> u32 {
        const JACOBIANS: u32 = CALC_RESIST_JACOBIAN | CALC_REACT_JACOBIAN;
        const LIM_RHS: u32 = CALC_RESIST_LIM_RHS | CALC_REACT_LIM_RHS;
        // The full API accepts additional caller requests. The solver modes
        // select their own calculations and preserve the caller's analysis flags.
        let solver_flags = flags & !(JACOBIANS | LIM_RHS | CALC_OP | CALC_NOISE);
        let mut flags = match self {
            Self::Full | Self::NoiseSources => flags | JACOBIANS | CALC_OP,
            Self::Newton | Self::Combined(_) | Self::DynamicResiduals => solver_flags | JACOBIANS,
            Self::StaticNewton => solver_flags | CALC_RESIST_JACOBIAN,
            Self::Residuals => solver_flags,
        } | CALC_RESIST_RESIDUAL
            | CALC_REACT_RESIDUAL;
        if flags & ENABLE_LIM != 0 {
            flags |= LIM_RHS
        }
        flags
    }

    fn residual_only(self) -> bool {
        matches!(self, Self::Residuals | Self::DynamicResiduals)
    }
}

// Keep the offset's base in its type so a loader target cannot be
// addressed relative to the native blob (or vice versa).
#[derive(Clone, Copy)]
struct Buffer<const STAMP: bool = false> {
    off: usize,
    len: usize,
}

type StampBuffer = Buffer<true>;

impl<const STAMP: bool> Buffer<STAMP> {
    fn pair(bytes: &mut usize, len: usize) -> Result<[Self; 2]> {
        Ok([Self::reserve(bytes, len)?, Self::reserve(bytes, len)?])
    }

    fn reserve(bytes: &mut usize, len: usize) -> Result<Self> {
        let off = bytes
            .checked_next_multiple_of(16)
            .ok_or_else(|| invalid("arena alignment overflow"))?;
        *bytes = len
            .checked_mul(size_of::<f64>())
            .and_then(|size| off.checked_add(size))
            .ok_or_else(|| invalid("buffer size overflow"))?;
        Ok(Self { off, len })
    }
}

// Each descriptor has two independent sets of offsets. Solve and state
// follow the native blob. Loader targets start at the instance's stamp.
pub(crate) struct Layout {
    native_stride: usize,
    solve: [Buffer; 2],
    state: [Buffer; 2],
    stamp_stride: usize,
    residual: [StampBuffer; 2],
    lim: [StampBuffer; 2],
    jac: [StampBuffer; 2],
    // Preserve the public, descriptor-sized +0 JQ view without clearing
    // or exposing a previous dynamic stamp in each instance.
    static_jq: OnceLock<Box<[f64]>>,
}

// Both strides are cache-line multiples so workers never share a line.
#[repr(C, align(64))]
#[derive(Clone, Copy)]
struct CacheLine([u8; 64]);

// Keep the owning Box in raw form so moving an arena never reborrows the
// allocation through a unique Box. Drop reconstructs it exactly once.
struct Allocation {
    words: NonNull<[MaybeUninit<CacheLine>]>,
}
impl Drop for Allocation {
    fn drop(&mut self) {
        // SAFETY: Allocation::new transferred this exact boxed slice, including its length. Only
        // the last Arc drops it.
        unsafe { drop(Box::from_raw(self.words.as_ptr())) }
    }
}
// Instance layouts are disjoint. Model storage is writable during private setup
// and read-only after publication. The final owner performs deallocation.
// SAFETY: Moving the owner preserves the fixed allocation and ownership of each disjoint region.
unsafe impl Send for Allocation {}
// SAFETY: Only private builders write models. Published models are immutable and each mutable
// instance region has one owner.
unsafe impl Sync for Allocation {}

// A batch has one fixed allocation. Keep the stamps contiguous in evaluation
// order, independent of the size of intervening native blobs and history.
struct Batch {
    memory: Arc<Allocation>,
    next_native: usize,
    native_end: usize,
    next_stamp: usize,
}

impl Batch {
    fn new<'a>(layouts: impl Iterator<Item = &'a Layout>) -> Result<Self> {
        let mut native = 0;
        let mut bytes = 0usize;
        for l in layouts {
            bytes = bytes
                .checked_add(l.native_stride + l.stamp_stride)
                .filter(|&n| n <= isize::MAX as usize)
                .ok_or_else(|| invalid("arena size overflow"))?;
            // A subset of the checked total above.
            native += l.native_stride;
        }
        Ok(Self {
            memory: Allocation::new(bytes)?,
            next_native: 0,
            native_end: native,
            next_stamp: native,
        })
    }

    // Walk the same immutable layouts used to size the allocation.
    fn take(&mut self, layout: &Layout) -> Storage {
        let storage = Storage {
            memory: self.memory.clone(),
            native_base: self.next_native,
            stamp_base: self.next_stamp,
        };
        self.next_native += layout.native_stride;
        self.next_stamp += layout.stamp_stride;
        assert!(self.next_native <= self.native_end);
        assert!(self.next_stamp <= self.memory.words.len() * size_of::<CacheLine>());
        storage
    }
}

struct Storage {
    memory: Arc<Allocation>,
    native_base: usize,
    stamp_base: usize,
}
impl Storage {
    fn ptr<T>(&self, off: usize) -> *mut T {
        self.memory.ptr(self.native_base + off)
    }
    fn buffer_ptr<const STAMP: bool>(&self, b: Buffer<STAMP>) -> *mut f64 {
        let base = if STAMP {
            self.stamp_base
        } else {
            self.native_base
        };
        self.memory.ptr(base + b.off)
    }
    fn values<const STAMP: bool>(&self, b: Buffer<STAMP>) -> &[f64] {
        // SAFETY: the descriptor layout reserves b.len aligned, initialized
        // doubles in this instance's region. Writes require a mutable arena.
        unsafe { std::slice::from_raw_parts(self.buffer_ptr(b), b.len) }
    }
    fn values_mut<const STAMP: bool>(&mut self, b: Buffer<STAMP>) -> &mut [f64] {
        // SAFETY: like Storage::values, with exclusive access to this arena's region.
        unsafe { std::slice::from_raw_parts_mut(self.buffer_ptr(b), b.len) }
    }
    fn copy(&mut self, a: Buffer, b: Buffer) {
        assert_eq!(a.len, b.len);
        // SAFETY: The two state buffers are distinct, equally sized ranges reserved by
        // Layout::new in this exclusive arena.
        unsafe { ptr::copy_nonoverlapping(self.buffer_ptr(a), self.buffer_ptr(b), a.len) }
    }
}

impl Layout {
    pub(crate) fn new(inst: usize, nodes: usize, states: usize, jac: usize) -> Result<Self> {
        let stride = |bytes: usize| {
            bytes
                .checked_next_multiple_of(align_of::<CacheLine>())
                .filter(|&b| b <= isize::MAX as usize)
                .ok_or_else(|| invalid("arena size overflow"))
        };
        // One extra addressable slot for ground.
        let nodes = nodes
            .checked_add(1)
            .ok_or_else(|| invalid("node count overflow"))?;
        let mut native = inst.max(1);
        let mut stamp = 0;
        let layout = Self {
            solve: Buffer::pair(&mut native, nodes)?,
            state: Buffer::pair(&mut native, states)?,
            native_stride: stride(native)?,
            residual: StampBuffer::pair(&mut stamp, nodes)?,
            lim: StampBuffer::pair(&mut stamp, nodes)?,
            jac: StampBuffer::pair(&mut stamp, jac)?,
            static_jq: OnceLock::new(),
            stamp_stride: stride(stamp)?,
        };
        // Reject an unaddressable descriptor at load time. Each stride
        // fits in isize, so the sum fits in usize.
        if layout.native_stride + layout.stamp_stride > isize::MAX as usize {
            return Err(invalid("arena size overflow"));
        }
        Ok(layout)
    }
}
impl Allocation {
    fn ptr<T>(&self, off: usize) -> *mut T {
        self.words.cast::<u8>().as_ptr().wrapping_add(off).cast()
    }

    fn new(bytes: usize) -> Result<Arc<Self>> {
        let lines = bytes.div_ceil(size_of::<CacheLine>());
        let mut words = Vec::new();
        words
            .try_reserve_exact(lines)
            .map_err(|e| OsdiError::LayoutMismatch(e.to_string()))?;
        words.resize(lines, MaybeUninit::new(CacheLine([0; 64])));
        let words = NonNull::new(Box::into_raw(words.into_boxed_slice())).unwrap();
        Ok(Arc::new(Self { words }))
    }
}

// Store explicit inputs, including exact floating-point bits and native "given" flags
// represented by the presence of a setter. String buffers stay at fixed addresses.
#[derive(Clone)]
struct Setting {
    scope: ParamScope,
    param: Parameter,
    value: Value,
}
#[derive(Clone, Hash, PartialEq, Eq)]
enum Value {
    Real(u64),
    Int(i32),
    String(Arc<CString>),
}

// Setup and evaluation share these exact $simparam inputs across all
// instances of a configured card. Keep them off the per-instance hot path.
#[derive(Clone, Copy, Hash, PartialEq, Eq)]
struct SimTolerances {
    epsmin: u64,
    ini_lim: u64,
    reltol: u64,
    abstol: u64,
    vntol: u64,
}

impl Default for SimTolerances {
    fn default() -> Self {
        Self {
            epsmin: 1e-28_f64.to_bits(),
            ini_lim: 0,
            reltol: 1e-4_f64.to_bits(),
            abstol: 1e-12_f64.to_bits(),
            vntol: 1e-6_f64.to_bits(),
        }
    }
}

// Only private, configured model storage can be handed to the setter.
// The transparent token cannot be constructed by the library's callers.
#[repr(transparent)]
pub(crate) struct SetupCard<'a>(Data, std::marker::PhantomData<&'a mut OsdiModel>);
impl<'a> SetupCard<'a> {
    fn new(model: &'a mut OsdiModel) -> Self {
        Self(model.storage.ptr(0), std::marker::PhantomData)
    }
}
pub(crate) type SetBypass = extern "C" fn(SetupCard<'_>, f64, u32, f64, f64);

#[derive(Clone, Copy, Hash, PartialEq, Eq)]
struct BypassOptions {
    radius_uv: u64,
    history_free: bool,
}
impl Default for BypassOptions {
    fn default() -> Self {
        Self {
            radius_uv: 100_f64.to_bits(),
            history_free: true,
        }
    }
}

// Only this exact setup was observed to be independent of the entity seed.
struct SeedProbe {
    settings: Box<[Setting]>,
    temperature: u64,
    terminals: Box<[u32]>,
}

fn same_settings(a: &[Setting], b: &[Setting]) -> bool {
    a.iter()
        .map(|s| (s.param.id, &s.value))
        .eq(b.iter().map(|s| (s.param.id, &s.value)))
}

/// Fixed-address native model data and the strings referenced by its parameter slots.
#[repr(align(64))]
pub struct OsdiModel {
    seed_independent: OnceLock<Option<SeedProbe>>,
    setup_conditions: Option<(u64, u64)>,
    tolerances: SimTolerances,
    bypass: BypassOptions,
    storage: Arc<Allocation>,
    sizes: Mutex<HashSet<Arc<Vec<u64>>>>,
    settings: Vec<Setting>,
}

impl OsdiModel {
    fn blank(bytes: usize) -> Result<Arc<Self>> {
        Ok(Arc::new(Self {
            seed_independent: OnceLock::new(),
            storage: Allocation::new(bytes.max(1))?,
            setup_conditions: None,
            tolerances: SimTolerances::default(),
            bypass: BypassOptions::default(),
            sizes: Mutex::default(),
            settings: Vec::new(),
        }))
    }
    // Each size image contains W, L, NF and the derived thermal fields.
    // Compare all bits so different temperatures or instance corrections
    // never alias. Only the set and live arenas own these fixed buffers.
    fn intern_size(&self, words: Vec<u64>) -> Arc<Vec<u64>> {
        let mut sizes = self.sizes.lock().unwrap();
        if let Some(existing) = sizes.get(&words) {
            return existing.clone();
        }
        let size = Arc::new(words);
        sizes.insert(size.clone());
        size
    }

    fn release_size(&self, size: Arc<Vec<u64>>) {
        let mut sizes = self.sizes.lock().unwrap_or_else(|e| e.into_inner());
        // Serialize both the count check and decrement with interning and
        // other drops, so two concurrent final owners cannot miss eviction.
        if Arc::strong_count(&size) == 2 {
            sizes.remove(&size);
        }
        drop(size);
    }

    /// Aligned native model blob size. Count once across arenas sharing this model.
    pub fn storage_bytes(&self) -> usize {
        self.storage.words.len() * size_of::<CacheLine>()
    }
}

#[derive(Clone, Default, Hash, Eq, PartialEq)]
struct ModelKey {
    descriptor: usize,
    tnom: u64,
    gmin: u64,
    tolerances: SimTolerances,
    bypass: BypassOptions,
    settings: Vec<(u32, Value)>,
}

impl ModelKey {
    fn normalize(
        &mut self,
        descriptor: usize,
        tnom: f64,
        gmin: f64,
        tolerances: SimTolerances,
        inputs: &[Setting],
        order: &mut Vec<usize>,
    ) {
        self.descriptor = descriptor;
        // Only nominal temperature reaches setup_model. Operating temperature
        // remains an exact input to setup_instance and qualification.
        self.tnom = tnom.to_bits();
        self.gmin = gmin.to_bits();
        self.tolerances = tolerances;

        // Keep the replay log intact. Sort indices so the last setter of each
        // descriptor ID (including aliases) wins without a stable sort buffer.
        order.clear();
        order.extend(0..inputs.len());
        order.sort_unstable_by_key(|&i| (inputs[i].param.id, std::cmp::Reverse(i)));
        order.dedup_by_key(|i| inputs[*i].param.id);
        self.settings.clear();
        self.settings.extend(order.iter().map(|&i| {
            let s = &inputs[i];
            (s.param.id, s.value.clone())
        }));
    }
}

#[derive(Default)]
pub(crate) struct ModelCache {
    models: HashMap<ModelKey, Weak<OsdiModel>>,
    // Protected by the same library lock as the weak entries. Only admitted
    // cards need an owned key, even when many distinct cards exceed the cap.
    lookup: ModelKey,
    order: Vec<usize>,
}

impl ModelCache {
    fn configure(&mut self, arena: &mut OsdiArena) -> Result<()> {
        self.lookup.normalize(
            arena.id as usize,
            arena.tnom,
            arena.gmin,
            arena.configured_model.tolerances,
            &arena.configured_model.settings,
            &mut self.order,
        );
        self.lookup.bypass = arena.configured_model.bypass;
        let result = self.lookup_or_setup(arena);
        // Release string references on both success and failure, keeping capacity.
        self.lookup.settings.clear();
        result
    }

    fn lookup_or_setup(&mut self, arena: &mut OsdiArena) -> Result<()> {
        if let Some(model) = self.models.get(&self.lookup).and_then(Weak::upgrade) {
            arena.configured_model = model;
            return Ok(());
        }
        arena.setup_private_model(&self.lookup)?;
        const MAX_CONFIGURED_MODELS: usize = 1024;
        if self.models.len() == self.models.capacity() || self.models.len() >= MAX_CONFIGURED_MODELS
        {
            self.models.retain(|_, model| model.strong_count() > 0);
        }
        if self.models.len() < MAX_CONFIGURED_MODELS {
            self.models
                .insert(self.lookup.clone(), Arc::downgrade(&arena.configured_model));
        }
        Ok(())
    }
}

/// Configure model defaults and instance overrides before native setup.
pub struct InstanceBuilder(OsdiArena, Vec<Setting>);

/// Fixed-address storage reserved before the first setup of a model card.
/// Each issued builder owns its region even after the slab cursor is dropped.
pub struct InstanceSlab {
    library: Arc<OsdiLibrary>,
    descriptor: usize,
    batch: Batch,
    config: OsdiArenaConfig,
    remaining: usize,
}

impl InstanceSlab {
    pub fn new(library: &Arc<OsdiLibrary>, model: &str, count: usize) -> Result<Self> {
        Self::new_with_config(library, model, count, OsdiArenaConfig::auto(false))
    }

    /// Set the policy for fresh instances. Template-based instances inherit
    /// the original arena's policy, just as they do outside a slab.
    pub fn new_with_config(
        library: &Arc<OsdiLibrary>,
        model: &str,
        count: usize,
        config: OsdiArenaConfig,
    ) -> Result<Self> {
        let descriptor = library
            .models
            .iter()
            .position(|m| m.name.eq_ignore_ascii_case(model))
            .ok_or_else(|| OsdiError::UnknownModel(model.into()))?;
        let layout = &library.models[descriptor].layout;
        let batch = Batch::new(std::iter::repeat_n(layout, count))?;
        Ok(Self {
            library: library.clone(),
            descriptor,
            batch,
            config,
            remaining: count,
        })
    }

    /// The first instance can configure a model. Subsequent instances can
    /// start from that template without replaying immutable inputs.
    pub fn take(&mut self, template: Option<&InstanceTemplate>) -> Result<InstanceBuilder> {
        if self.remaining == 0
            || template.is_some_and(|t| {
                t.descriptor != self.descriptor || !Arc::ptr_eq(&t.library, &self.library)
            })
        {
            return Err(invalid("invalid instance slab binding"));
        }
        let model = &self.library.models[self.descriptor];
        let storage = self.batch.take(&model.layout);
        self.remaining -= 1;
        Ok(match template {
            Some(t) => t.builder(storage),
            None => InstanceBuilder::new(
                &self.library,
                self.descriptor,
                storage,
                OsdiModel::blank(model.model_bytes)?,
                Arc::default(),
                self.config,
            ),
        })
    }
}

/// Immutable model and layout of a configured instance, for building private
/// workers. Native setup still runs for every instance and may change its layout.
#[derive(Clone)]
pub struct InstanceTemplate {
    library: Arc<OsdiLibrary>,
    descriptor: usize,
    config: OsdiArenaConfig,
    entity_seed: u32,
    model: Arc<OsdiModel>,
    scatter: Arc<ScatterMap>,
}

impl InstanceTemplate {
    /// Allocate a fresh instance without replaying immutable model parameters.
    pub fn instance(&self) -> Result<InstanceBuilder> {
        let layout = self.layout();
        Ok(self.builder(Batch::new(std::iter::once(layout))?.take(layout)))
    }

    /// Lay out native blobs and stamps by library, descriptor and configured
    /// model. Only the offsets are permuted. Callbacks and setup still visit
    /// the original sequence. Never relocate a live native instance, which
    /// can contain pointers into its own blob or stamp.
    pub fn grouped_builders<'a>(
        templates: impl Iterator<Item = &'a Self>,
    ) -> Result<impl Iterator<Item = InstanceBuilder> + 'a> {
        let bindings: Vec<_> = templates.collect();
        let mut batch = Batch::new(bindings.iter().map(|t| t.layout()))?;
        let mut order: Vec<_> = (0..bindings.len()).collect();
        order.sort_by_key(|&i| {
            let t = bindings[i];
            (Arc::as_ptr(&t.library), t.descriptor, Arc::as_ptr(&t.model))
        });
        let mut slots: Vec<_> = (0..bindings.len()).map(|_| None).collect();
        for i in order {
            slots[i] = Some(batch.take(bindings[i].layout()));
        }
        Ok(bindings
            .into_iter()
            .zip(slots)
            .map(|(t, s)| t.builder(s.unwrap())))
    }

    /// Allocate disjoint native regions for a worker's instances in one block.
    pub fn instances<'a>(
        templates: impl Iterator<Item = &'a Self>,
    ) -> Result<Vec<InstanceBuilder>> {
        Ok(Self::builders(templates)?.collect())
    }

    /// Stream builders from one fixed-address allocation. A worker can set up
    /// each arena immediately without materializing a second array of arenas.
    pub fn builders<'a>(
        templates: impl Iterator<Item = &'a Self>,
    ) -> Result<impl Iterator<Item = InstanceBuilder> + 'a> {
        let mut bindings = Vec::new();
        bindings
            .try_reserve_exact(templates.size_hint().0)
            .map_err(|e| OsdiError::LayoutMismatch(e.to_string()))?;
        let mut batch = Batch::new(templates.map(|t| {
            bindings.push(t);
            t.layout()
        }))?;
        Ok(bindings
            .into_iter()
            .map(move |t| t.builder(batch.take(t.layout()))))
    }

    fn layout(&self) -> &Layout {
        &self.library.models[self.descriptor].layout
    }

    fn builder(&self, storage: Storage) -> InstanceBuilder {
        let mut builder = InstanceBuilder::new(
            &self.library,
            self.descriptor,
            storage,
            self.model.clone(),
            self.scatter.clone(),
            self.config,
        );
        builder.set_entity_seed(self.entity_seed);
        builder
    }
}

// String slots are discovered through access() and may vary by instance.
// Without strings the descriptor alone determines every snapshot range.
struct InstanceStrings {
    fixups: Vec<(usize, *mut c_char)>,
    numeric_ranges: Vec<std::ops::Range<usize>>,
}

// Share the allocation already used for per-device profiling. The stamp
// clock is independent of limiter epochs, which can run backwards on retry.
#[derive(Default)]
struct BatchHistory {
    hits: [u64; 3],
    stamp_gen: u64,
    resident: u32,
    coefficient: Option<u64>,
}

impl BatchHistory {
    fn invalidate(&mut self) {
        self.resident = 0;
        self.stamp_gen = self
            .stamp_gen
            .checked_add(1)
            .expect("stamp clock exhausted");
    }

    fn select(&mut self, preset: u32, stamp: MappedStamp) {
        let coefficient = match stamp {
            MappedStamp::Transient(k) => Some(k.to_bits()),
            MappedStamp::Newton => None,
            MappedStamp::Residual => self.coefficient,
        };
        if self.resident != 0 && (self.resident != preset || self.coefficient != coefficient) {
            self.invalidate();
        }
        if !matches!(stamp, MappedStamp::Residual) {
            self.coefficient = coefficient;
        }
    }
}

// The pinned PSP chord and the 0.5 step protocol are mutually exclusive.
// Keep the legacy hot path within three cache lines.
enum Transient {
    Idle,
    FixedIntegrals(Box<[qualification::FixedIntegral]>),
    // The native template owns the anchor across limiter state restores.
    BerkeleyBatch {
        // Last evaluation that changed committed limiter bits. Zero means
        // untracked. Fits alongside the existing bank within three cache lines.
        state_epoch: u64,
        // Consumed only by a successful Taylor-enabled native batch.
        reset_bypass: bool,
        bits: u32,
        history: Box<BatchHistory>,
        hot: Option<Box<mx_hot::MxHot>>,
    },
    Chord(f64, f64, f64),
    Osdi05(Box<Runtime05>),
}

impl OsdiArena {
    fn berkeley(&mut self) -> &mut Transient {
        if !matches!(self.transient, Transient::BerkeleyBatch { .. }) {
            // Establish identity at bank creation so capture is strictly read-only.
            self.owner.get_or_init(Default::default);
            self.transient = Transient::BerkeleyBatch {
                state_epoch: 0,
                reset_bypass: true,
                bits: 0,
                history: Box::new(BatchHistory {
                    stamp_gen: self.last_issued_epoch,
                    ..Default::default()
                }),
                hot: None,
            };
        }
        &mut self.transient
    }
}

impl Transient {
    fn fixed_integrals(&self) -> &[qualification::FixedIntegral] {
        match self {
            Self::FixedIntegrals(states) => states,
            Self::Osdi05(rt) => &rt.fixed_integrals,
            _ => &[],
        }
    }

    fn state_epoch(&self) -> u64 {
        match self {
            Self::BerkeleyBatch { state_epoch, .. } => *state_epoch,
            _ => 0,
        }
    }

    fn can_reuse(&self) -> bool {
        matches!(
            self,
            Self::BerkeleyBatch {
                reset_bypass: false,
                ..
            }
        )
    }

    fn resident(&self) -> u32 {
        match self {
            Self::BerkeleyBatch {
                history,
                reset_bypass: false,
                ..
            } => history.resident,
            _ => 0,
        }
    }

    // The native anchor can outlive the host stamp, e.g. on a state-only restore.
    fn forget_stamp(&mut self) {
        if let Self::BerkeleyBatch {
            history, bits, hot, ..
        } = self
        {
            history.invalidate();
            if let Some(h) = hot {
                h.forget_stamp();
            }
            *bits = 0;
        }
    }
}

#[derive(Default)]
struct Runtime05 {
    events: Option<Arc<events::History>>,
    fixed_integrals: Box<[qualification::FixedIntegral]>,
    entity_seed: u32,
    // Solver context spans all Newton retries, independent of snapshot restores.
    origin: Option<f64>,
    pending: Option<StepInfo>,
}

#[derive(Debug, Clone, Copy)]
struct StepInfo {
    corner: bool,
    time: f64,
    dt: f64,
    flags: u32,
    gmin: f64,
}

/// Fixed-address storage for one configured instance. Every native pointer target
/// belongs to its instance storage, shared model, retained strings, or loaded library.
#[repr(C, align(64))]
pub struct OsdiArena {
    // Keep the callback inputs and the mutable evaluation state together.
    storage: Storage,
    configured_model: Arc<OsdiModel>,
    lib: Arc<OsdiLibrary>,
    // OSDI_NUM_DESCRIPTORS is u32. Keep the policy beside the index
    // without growing the three-cache-line arena.
    id: u32,
    config: OsdiArenaConfig,
    gate_step_exponent: u16,
    scatter: Arc<ScatterMap>,
    tnom: f64,
    epoch: u64,
    last_issued_epoch: u64,
    transient: Transient,
    // State refresh only needs the first two cache lines of the arena.
    owner: std::cell::OnceCell<Arc<()>>,
    // Compact rows are bounded by the descriptor's u32 node count.
    active_nodes: u32,
    psp_stamp: PspStamp,
    combined: bool,
    probing: bool,
    // Index of the committed buffers. The other pair is callback scratch.
    current: bool,

    junctions: Option<Box<bsim4::Junctions>>,
    strings: Option<Box<InstanceStrings>>,
    // Freeze the builder's replay log to keep the size owner within three cache lines.
    settings: Box<[Setting]>,
    shared_size: Option<Arc<Vec<u64>>>,
    temperature: f64,
    report: Option<Arc<PurityReport>>,
    gmin: f64,
}

// Moving the owner leaves its backing allocation and CStrings fixed. The native
// contract permits thread migration. Raw pointers prevent Sync and all calls
// (including access) require exclusive mutable access.
// SAFETY: The DSO permits thread migration. Moving the arena leaves its storage and retained
// strings at fixed addresses.
unsafe impl Send for OsdiArena {}

impl Drop for OsdiArena {
    fn drop(&mut self) {
        if let Some(size) = self.shared_size.take() {
            self.configured_model.release_size(size);
        }
    }
}

/// Live evaluation inputs. Setup, transient and ordinary DC use unity drive.
#[derive(Clone, Copy)]
pub struct EvalBias {
    pub gmin: f64,
    pub source_scale: f64,
}

impl From<f64> for EvalBias {
    fn from(gmin: f64) -> Self {
        Self {
            gmin,
            source_scale: 1.,
        }
    }
}

pub const SIMULATOR_VERSION: f64 = 47.;

/// OSDI 0.4 OsdiSimParas, numeric null-terminated name/value arrays.
/// ngspice 47 src/osdi/osdiload.c get_simparams supplies temperatures in
/// Celsius, convergence options and source scaling. Advertise compatibility
/// version 47 and the live DC source scale. CMC Verilog-A $simparam geometry and
/// junction defaults use unity scale, zero shrink and 1 A current limits.
/// Deliberately omit iteration so setup, trials and replay agree.
struct HostSimParamTable;

impl HostSimParamTable {
    fn with_paras<T>(
        bias: impl Into<EvalBias>,
        tnom: f64,
        tolerances: SimTolerances,
        f: impl FnOnce(&mut OsdiSimParas) -> T,
    ) -> T {
        // OSDI models scan until the null name and supply their own defaults for
        // absent keys. Keep "iteration" absent so probes and replays see the same inputs.
        let EvalBias { gmin, source_scale } = bias.into();
        let imax = 1.0;
        let params = [
            (c"gmin".as_ptr(), gmin),
            (c"tnom".as_ptr(), tnom - 273.15), // Verilog-A uses degrees Celsius.
            (c"gdev".as_ptr(), gmin),          // Follow the active gmin through homotopy.
            (c"scale".as_ptr(), 1.),
            (c"shrink".as_ptr(), 0.), // CMC/Verilog-A shrink percentage (0.0 = no shrink).
            (c"reltol".as_ptr(), f64::from_bits(tolerances.reltol)),
            (c"epsmin".as_ptr(), f64::from_bits(tolerances.epsmin)),
            (c"iniLim".as_ptr(), f64::from_bits(tolerances.ini_lim)),
            (c"sourceScaleFactor".as_ptr(), source_scale),
            (c"simulatorVersion".as_ptr(), SIMULATOR_VERSION),
            (c"abstol".as_ptr(), f64::from_bits(tolerances.abstol)),
            (c"vntol".as_ptr(), f64::from_bits(tolerances.vntol)),
            (c"imax".as_ptr(), imax),
            (c"pnjmaxi".as_ptr(), imax),
            (ptr::null(), 0.),
        ];
        let mut names = params.map(|(name, _)| name.cast_mut());
        let mut vals = params.map(|(_, value)| value);
        let mut empty = [ptr::null_mut()];
        f(&mut OsdiSimParas {
            names: names.as_mut_ptr(),
            vals: vals.as_mut_ptr(),
            names_str: empty.as_mut_ptr(),
            vals_str: ptr::null_mut(),
        })
    }
}

// SAFETY: The native setup contract uses the host C allocator for error arrays.
unsafe extern "C" {
    fn free(p: Data);
}

fn setup_status(
    stage: &'static str,
    entity_seed: u32,
    call: impl FnOnce(*mut OsdiInitInfo),
) -> Result<()> {
    let mut info = OsdiInitInfo05 {
        base: OsdiInitInfo {
            flags: 0,
            num_errors: 0,
            errors: ptr::null_mut(),
        },
        entity_seed,
    };
    // Derive the callback pointer from the entire allocation so 0.5 can read the tail.
    call((&raw mut info).cast::<OsdiInitInfo>());
    let info = info.base;
    // A malformed pointer must never reach free, even for an empty array.
    if !info.errors.is_aligned() || (info.num_errors != 0 && info.errors.is_null()) {
        let reason = if info.errors.is_null() {
            "null"
        } else {
            "misaligned"
        };
        return Err(invalid(format!(
            "{stage} setup errors: {reason} pointer with num_errors={}",
            info.num_errors
        )));
    }
    // SAFETY: the DSO supplies the allocation extent and initializes each code.
    // Only a recognized code identifies an initialized union field.
    let errors = unsafe { crate::library::array(info.errors, info.num_errors, "setup errors")? };
    let reports: Vec<_> = errors
        .iter()
        .map(|e| OsdiInitErrorReport {
            code: e.code,
            parameter_id: match e.code {
                // SAFETY: This discriminant selects the initialized parameter_id union member.
                INIT_ERR_OUT_OF_BOUNDS => Some(unsafe { e.payload.parameter_id }),
                _ => None,
            },
        })
        .collect();
    // SAFETY: reports own their data and the DSO uses the C allocator.
    unsafe { free(info.errors.cast()) };
    if info.flags != 0 || !reports.is_empty() {
        return Err(OsdiError::SetupFailed {
            stage,
            flags: info.flags,
            errors: reports,
        });
    }
    Ok(())
}

impl InstanceBuilder {
    pub(crate) fn allocate(
        lib: &Arc<OsdiLibrary>,
        ids: &[usize],
        config: OsdiArenaConfig,
    ) -> Result<Vec<Self>> {
        let mut batch = Batch::new(ids.iter().map(|&id| &lib.models[id].layout))?;
        let mut builders = Vec::new();
        builders
            .try_reserve_exact(ids.len())
            .map_err(|e| OsdiError::LayoutMismatch(e.to_string()))?;
        let empty = Arc::<ScatterMap>::default();
        let mut blanks = HashMap::new();
        for &id in ids {
            let blank = match blanks.entry(id) {
                std::collections::hash_map::Entry::Occupied(e) => e.into_mut(),
                std::collections::hash_map::Entry::Vacant(e) => {
                    e.insert(OsdiModel::blank(lib.models[id].model_bytes)?)
                }
            };
            builders.push(Self::new(
                lib,
                id,
                batch.take(&lib.models[id].layout),
                blank.clone(),
                empty.clone(),
                config,
            ));
        }
        Ok(builders)
    }

    fn new(
        lib: &Arc<OsdiLibrary>,
        id: usize,
        storage: Storage,
        model: Arc<OsdiModel>,
        scatter: Arc<ScatterMap>,
        config: OsdiArenaConfig,
    ) -> Self {
        // Some OpenVAF implicit equations use the Jacobian request bits to
        // select their dynamic branch. PSP103VA and the Berkeley BSIM4 adapter have
        // explicit charge contributions and need neither bit for F or Q.
        // Resolve this once per arena, including on the qualification path.
        let descriptor = &lib.models[id].name;
        let combine_psp = lib.is_pinned_psp103(descriptor);
        let arena = OsdiArena {
            configured_model: model,
            storage,
            current: true,
            id: id as u32,
            config,
            gate_step_exponent: 0,
            psp_stamp: if combine_psp {
                PspStamp::Combined
            } else {
                PspStamp::Ordinary
            },
            active_nodes: scatter.local_to_external.len() as u32,
            combined: false,
            probing: false,
            transient: if lib.version() == crate::AbiVersion::V0_5 {
                Transient::Osdi05(Box::default())
            } else {
                Transient::Idle
            },
            junctions: None,
            owner: Default::default(),
            epoch: 0,
            last_issued_epoch: 0,
            strings: None,
            settings: Box::default(),
            shared_size: None,
            temperature: 300.15,
            scatter,
            report: None,
            tnom: 300.15,
            gmin: 1e-12,
            lib: lib.clone(),
        };
        Self(arena, Vec::new())
    }
    pub fn node_names(&self) -> &[String] {
        self.0.node_names()
    }
    pub fn num_terminals(&self) -> usize {
        self.0.model().terminals
    }
    fn is_bsim_version(&self, scope: ParamScope, name: &str) -> bool {
        let model = &self.0.model().name;
        scope == ParamScope::Model
            && name.eq_ignore_ascii_case("version")
            && (crate::mos::is_bsim3(model)
                || model.eq_ignore_ascii_case("bsim4")
                || model.eq_ignore_ascii_case("bsim4va")
                || model.eq_ignore_ascii_case("bsim4_ecl"))
    }

    /// Seed only the instance callback. The immutable shared model has
    /// no instance path and must not depend on which lane was set up first.
    pub fn set_entity_seed(&mut self, seed: u32) {
        if let Transient::Osdi05(runtime) = &mut self.0.transient {
            runtime.entity_seed = seed;
        }
    }

    /// Set the absolute current and voltage tolerances seen by $simparam.
    /// Templates inherit the original model's tolerances and cannot change them.
    pub fn set_sim_tolerances(&mut self, abstol: f64, vntol: f64) -> Result<()> {
        self.set_newton_tolerances(
            f64::from_bits(self.0.configured_model.tolerances.reltol),
            abstol,
            vntol,
        )
    }

    pub fn set_newton_tolerances(&mut self, reltol: f64, abstol: f64, vntol: f64) -> Result<()> {
        if ![reltol, abstol, vntol]
            .iter()
            .all(|v| v.is_finite() && *v > 0.)
        {
            return Err(invalid(
                "reltol, abstol and vntol must be finite and positive",
            ));
        }
        let tolerances = SimTolerances {
            reltol: reltol.to_bits(),
            abstol: abstol.to_bits(),
            vntol: vntol.to_bits(),
            ..self.0.configured_model.tolerances
        };
        if self.0.configured_model.tolerances != tolerances {
            self.0.private_builder_model()?;
            Arc::get_mut(&mut self.0.configured_model)
                .expect("private model")
                .tolerances = tolerances;
        }
        Ok(())
    }

    /// Configure the numerical floor and initial limiting option seen by VA.
    pub fn set_sim_limits(&mut self, epsmin: f64, ini_lim: f64) -> Result<()> {
        if !epsmin.is_finite() || epsmin <= 0. || !ini_lim.is_finite() {
            return Err(invalid("invalid epsmin or iniLim"));
        }
        let limits = SimTolerances {
            epsmin: epsmin.to_bits(),
            ini_lim: ini_lim.to_bits(),
            ..self.0.configured_model.tolerances
        };
        if limits != self.0.configured_model.tolerances {
            self.0.private_builder_model()?;
            Arc::get_mut(&mut self.0.configured_model)
                .expect("private model")
                .tolerances = limits;
        }
        Ok(())
    }

    /// Fixed before sharing a configured card with worker instances.
    pub fn set_bypass_options(&mut self, radius_uv: f64, history_free: bool) -> Result<()> {
        if !radius_uv.is_finite() || radius_uv < 0. {
            return Err(invalid("invalid bypass radius"));
        }
        let bypass = BypassOptions {
            radius_uv: radius_uv.to_bits(),
            history_free,
        };
        if self.0.configured_model.bypass != bypass {
            self.0.private_builder_model()?;
            Arc::get_mut(&mut self.0.configured_model)
                .expect("private model")
                .bypass = bypass;
        }
        Ok(())
    }

    pub fn set_param_numeric(&mut self, scope: ParamScope, name: &str, value: f64) -> Result<()> {
        let param = self.0.scalar_parameter(scope, name)?;
        let value = if param.flags & PARA_TY_MASK != PARA_TY_INT {
            value
        } else if scope == ParamScope::Model
            && name.eq_ignore_ascii_case("level")
            && value == 103.6
            && crate::mos::is_psp103(&self.0.model().name)
        {
            // SG13G2 cards use the PSP release number. The descriptor's
            // integer LEVEL denotes the model family, as in the SPICE router.
            103.
        } else {
            crate::ParamType::Int
                .numeric(value)
                .ok_or_else(|| OsdiError::InvalidIntegerParam {
                    scope,
                    name: name.into(),
                    value,
                })?
        };
        if self.0.model().name.eq_ignore_ascii_case("bsimcmg_va")
            && name.eq_ignore_ascii_case("nfin")
            && (!value.is_finite() || value <= 0.)
        {
            return Err(invalid("BSIM-CMG requires finite nfin > 0"));
        }
        let value = if self.0.is_berkeley_bsim4() {
            bsim4::numeric(name, value, param, false)?
        } else if self.0.model().name.eq_ignore_ascii_case("bsim4va") {
            bsim4::numeric(name, value, param, true)?
        } else if crate::mos::is_bsim3(&self.0.model().name) {
            match name.to_ascii_lowercase().as_str() {
                "type" if value.abs() != 1. => return Err(invalid("BSIM3 type must be +1 or -1")),
                "l" | "w" | "m" | "$mfactor" if value <= 0. => {
                    return Err(invalid(format!("nonpositive BSIM3 {name}")));
                }
                _ => value,
            }
        } else {
            value
        };
        let value = match param.flags & PARA_TY_MASK {
            PARA_TY_REAL if value.is_finite() => Value::Real(value.to_bits()),
            PARA_TY_INT if value == f64::from(value as i32) => Value::Int(value as i32),
            PARA_TY_STR if value.is_finite() && self.is_bsim_version(scope, name) => {
                return self.set_string_param(scope, name, &value.to_string());
            }
            _ => return Err(invalid(format!("invalid numeric value for {name}"))),
        };
        self.apply(Setting {
            scope,
            param,
            value,
        })
    }
    pub fn set_real_param(&mut self, scope: ParamScope, name: &str, value: f64) -> Result<()> {
        self.set(scope, name, Value::Real(value.to_bits()))
    }
    pub fn set_int_param(&mut self, scope: ParamScope, name: &str, value: i32) -> Result<()> {
        self.set(scope, name, Value::Int(value))
    }
    pub fn set_string_param(&mut self, scope: ParamScope, name: &str, value: &str) -> Result<()> {
        if scope == ParamScope::Model
            && name.eq_ignore_ascii_case("version")
            && matches!(
                self.0.scalar_parameter(scope, name)?.flags & PARA_TY_MASK,
                PARA_TY_REAL | PARA_TY_INT
            )
        {
            if !self.is_bsim_version(scope, name) {
                let number = value
                    .parse()
                    .map_err(|_| invalid(format!("invalid model version {value}")))?;
                return self.set_param_numeric(scope, name, number);
            }
            // Numeric BSIM descriptors concatenate the minor and patch digits
            // after the decimal point (3.2.4 -> 3.24, 4.8.0 -> 4.8).
            let number = if let Some((release, patch)) = value.rsplit_once('.')
                && let Some((major, minor)) = release.split_once('.')
                && [major, minor, patch]
                    .iter()
                    .all(|s| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()))
            {
                format!("{release}{patch}").parse()
            } else {
                value.parse()
            }
            .map_err(|_| invalid(format!("invalid BSIM version {value}")))?;
            return self.set_param_numeric(scope, name, number);
        }
        let value = CString::new(value).map_err(|err| OsdiError::ParamStringNul {
            scope,
            name: name.into(),
            position: err.nul_position(),
        })?;
        self.set(scope, name, Value::String(Arc::new(value)))
    }
    fn set(&mut self, scope: ParamScope, name: &str, value: Value) -> Result<()> {
        let ty = match value {
            Value::Real(_) => PARA_TY_REAL,
            Value::Int(_) => PARA_TY_INT,
            Value::String(_) => PARA_TY_STR,
        };
        let param = self.0.parameter(scope, name, ty)?;
        self.apply(Setting {
            scope,
            param,
            value,
        })
    }
    fn apply(&mut self, setting: Setting) -> Result<()> {
        if setting.param.structural {
            return Err(OsdiError::StructuralParameter);
        }
        if setting.scope == ParamScope::Model {
            self.0.private_builder_model()?;
        }
        let p = self.0.access(setting.param, setting.scope, true)?;
        // SAFETY: access checked the writable scalar slot against the private blob. The setting
        // retains any CString for the lifetime of the slot.
        unsafe {
            match &setting.value {
                Value::Real(v) => p.cast::<f64>().write(f64::from_bits(*v)),
                Value::Int(v) => p.cast::<i32>().write(*v),
                Value::String(v) => p.cast::<*const c_char>().write(v.as_ptr()),
            }
        }
        match setting.scope {
            ParamScope::Model => Arc::get_mut(&mut self.0.configured_model)
                .expect("unpublished builder model")
                .settings
                .push(setting),
            ParamScope::Instance => {
                // Workers commonly supply one mismatch override. Avoid a
                // grow-to-four followed by a shrink when freezing the log.
                if self.1.is_empty() {
                    self.1.reserve_exact(1);
                }
                self.1.push(setting);
            }
        }
        Ok(())
    }
    pub fn get_real_param(&mut self, scope: ParamScope, name: &str) -> Result<f64> {
        self.0.get_real_param(scope, name)
    }
    pub fn get_int_param(&mut self, scope: ParamScope, name: &str) -> Result<i32> {
        self.0.get_int_param(scope, name)
    }
    pub fn get_string_param(&mut self, scope: ParamScope, name: &str) -> Result<String> {
        self.0.get_string_param(scope, name)
    }

    /// Connected terminals are in descriptor order. Pass GROUND for a grounded
    /// terminal. Unconnected trailing terminals and internal nodes get circuit
    /// IDs consecutively from first_internal after collapsing. Temperature is K.
    pub fn setup(
        self,
        temperature: f64,
        terminals: &[u32],
        first_internal: u32,
    ) -> Result<OsdiArena> {
        self.setup_with_report(temperature, terminals, first_internal, 300.15, None)
    }

    /// Use the supplied classification for an identical model card with default
    /// instance settings. Explicit instance settings require qualification.
    pub fn setup_with_report(
        self,
        temperature: f64,
        terminals: &[u32],
        first_internal: u32,
        tnom: f64,
        report: Option<&PurityReport>,
    ) -> Result<OsdiArena> {
        self.setup_with_gmin(temperature, terminals, first_internal, tnom, 1e-12, report)
    }

    /// As `setup_with_report`, passing an explicit `$simparam("gmin")` to `setup_model`
    /// and `setup_instance` (used by models such as PSP103 that read `gmin` in `initial_model`).
    pub fn setup_with_gmin(
        self,
        temperature: f64,
        terminals: &[u32],
        first_internal: u32,
        tnom: f64,
        gmin: f64,
        report: Option<&PurityReport>,
    ) -> Result<OsdiArena> {
        let mut arena = self.setup_native(temperature, terminals, first_internal, tnom, gmin)?;
        arena.report = Some(Arc::new(if let Some(report) = report {
            let max = arena.qualification_witness()?;
            let mut report = if arena.settings.is_empty()
                && !arena.model_uses_abstime()
                && !arena.has_accept()
                && !arena.has_events()
            {
                report.clone()
            } else {
                arena.full_report()?
            };
            report.max_col_sum = report.max_col_sum.max(max);
            report.require_charge_conservation()?;
            report
        } else {
            arena.full_report()?
        }));
        arena.identify_fixed_integrals()?;
        Ok(arena)
    }

    /// Look up a certificate for this library image after native setup resolves
    /// its collapse flags, compact wiring and configured parameter values.
    pub fn setup_cached(
        self,
        temperature: f64,
        terminals: &[u32],
        first_internal: u32,
        tnom: f64,
        gmin: f64,
        cache: &QualificationCache,
    ) -> Result<OsdiArena> {
        let mut arena = self.setup_native(temperature, terminals, first_internal, tnom, gmin)?;
        arena.report = Some(cache.certify(&mut arena)?);
        arena.identify_fixed_integrals()?;
        Ok(arena)
    }

    fn setup_native(
        self,
        temperature: f64,
        terminals: &[u32],
        first_internal: u32,
        tnom: f64,
        gmin: f64,
    ) -> Result<OsdiArena> {
        let mut a = self.0;
        a.settings = self.1.into_boxed_slice();
        a.temperature = temperature;
        a.tnom = tnom;
        a.gmin = gmin;
        let lib = a.lib.clone();
        let m = &lib.models[a.id as usize];
        if terminals.len() > m.wiring_limit() {
            return Err(OsdiError::InvalidNodeIndex {
                index: terminals.len(),
                count: m.wiring_limit(),
            });
        }
        if [temperature, tnom]
            .iter()
            .any(|t| !t.is_finite() || *t <= 0.)
            || !gmin.is_finite()
            || gmin < 0.
        {
            return Err(invalid(
                "temperature must be positive K and gmin finite >= 0",
            ));
        }
        // setup_model sees only the model card and simulator parameters. Temperature,
        // wiring and geometry overrides are consumed by setup_instance below.
        let conditions = (tnom.to_bits(), gmin.to_bits());
        if let Some(original) = a.configured_model.setup_conditions {
            if original != conditions {
                return Err(invalid("configured model Tnom or gmin mismatch"));
            }
        } else {
            lib.configured.lock().unwrap().configure(&mut a)?;
        }
        let inst = a.data().0;
        // SAFETY: The loader validates the map, state indices, collapse bytes and optional tail
        // slot against the instance layout. The map spans all descriptor nodes even
        // when trailing MOS pins are omitted. Setup gets only the connected terminal
        // count, live private storage and scoped parameter/status buffers. OSDI 0.5
        // preserves initialized setup bytes for the seed comparison.
        unsafe {
            let setup = |a: &mut OsdiArena| -> Result<()> {
                let (inst, model) = a.data();
                let map = a.storage.ptr::<u32>(m.mapping as usize);
                for i in 0..m.nodes.len() {
                    map.add(i).write(i as u32)
                }
                // V1 gives the native setup callback private zeroed scratch.
                // The loader validated the trailing pointer slot and alignment.
                let mut size = Vec::<u64>::new();
                if m.shared_size_words != 0 {
                    size.try_reserve_exact(m.shared_size_words)
                        .map_err(|e| OsdiError::LayoutMismatch(e.to_string()))?;
                    size.resize(m.shared_size_words, 0);
                    a.storage
                        .ptr::<Data>(m.inst_bytes - size_of::<Data>())
                        .write(size.as_mut_ptr().cast());
                }
                let handle = a.callback_handle();
                let status = HostSimParamTable::with_paras(
                    gmin,
                    tnom,
                    a.configured_model.tolerances,
                    |paras| {
                        setup_status("instance", a.entity_seed(), |out| {
                            // 0.5 reads the initialization request before writing status.
                            if m.module_flags & MODULEFLAG_HIDDEN_STATE != 0
                                || !m.events.transitions.is_empty()
                            {
                                (*out).flags = INIT_HIDDEN_STATE;
                            }
                            (m.setup_instance)(
                                handle,
                                inst,
                                model,
                                temperature,
                                terminals.len().min(m.terminals) as u32,
                                paras,
                                out,
                            )
                        })
                    },
                );
                crate::limiter::check_log(handle)?;
                status?;
                if !size.is_empty() {
                    let shared = a.configured_model.intern_size(size);
                    a.storage
                        .ptr::<Data>(m.inst_bytes - size_of::<Data>())
                        .write(shared.as_ptr().cast_mut().cast());
                    a.shared_size = Some(shared);
                }
                Ok(())
            };
            setup(&mut a)?;
            if lib.version() == crate::AbiVersion::V0_5 {
                // Probe once per configured card, before binding arena-local
                // Jacobian pointers. A failed alternate seed cannot justify reuse.
                a.configured_model.seed_independent.get_or_init(|| {
                    let probe = || -> Result<bool> {
                        let mut other = a.instance_template().instance()?;
                        other.set_entity_seed(!a.entity_seed());
                        for setting in &a.settings {
                            other.apply(setting.clone())?;
                        }
                        setup(&mut other.0)?;
                        // Both zero-filled allocations cover the validated instance
                        // extent. Compare before binding arena-local Jacobian pointers.
                        let bytes = std::slice::from_raw_parts(inst.cast::<u8>(), m.inst_bytes);
                        let alternate =
                            std::slice::from_raw_parts(other.0.data().0.cast::<u8>(), m.inst_bytes);
                        Ok(bytes == alternate)
                    };
                    probe().unwrap_or(false).then(|| SeedProbe {
                        settings: a.settings.clone(),
                        temperature: temperature.to_bits(),
                        terminals: terminals.into(),
                    })
                });
            }
            let collapsed = if m.pairs.is_empty() {
                &[]
            } else {
                std::slice::from_raw_parts(a.storage.ptr(m.collapsed as usize), m.pairs.len())
            };
            // Only reuse immutable wiring after this instance has made its
            // own collapse requests. Keep at most one weak hint per descriptor.
            let matches = |map: &ScatterMap| {
                !map.node_mapping.is_empty()
                    && map.terminals == terminals
                    && map.first_internal == first_internal
                    && map.collapse_bits == collapsed
            };
            if !matches(&a.scatter) {
                let previous = m.last_scatter.lock().unwrap().upgrade();
                let scatter = match previous {
                    Some(map) if matches(&map) => map,
                    _ => {
                        let map =
                            Arc::new(ScatterMap::build(m, terminals, first_internal, collapsed)?);
                        *m.last_scatter.lock().unwrap() = Arc::downgrade(&map);
                        map
                    }
                };
                a.replace_scatter(scatter);
            }
            a.bind_nodes();
            for i in 0..m.states {
                a.storage
                    .ptr::<u32>(m.state_idx as usize)
                    .add(i)
                    .write(i as u32)
            }
        }
        if !m.strings.is_empty() {
            let mut fixups = Vec::with_capacity(m.strings.len());
            for p in &m.strings {
                let slot = a.access(*p, ParamScope::Instance, false)?;
                let off = slot
                    .addr()
                    .checked_sub(inst.addr())
                    .filter(|&n| {
                        n.checked_add(size_of::<Data>())
                            .is_some_and(|e| e <= m.inst_bytes)
                    })
                    .ok_or_else(|| invalid("instance string slot outside blob"))?;
                if m.events
                    .transitions
                    .iter()
                    .any(|tr| tr.output_offset as usize == off)
                {
                    return Err(invalid("transition output overlaps string pointer"));
                }
                // SAFETY: access checked pointer alignment and the range check above covers the
                // entire initialized string slot.
                fixups.push((off, unsafe { slot.cast::<*mut c_char>().read() }));
            }
            let numeric_ranges = if a.stateless_instance() {
                Vec::new()
            } else {
                a.snapshot_ranges(&fixups)?
            };
            a.strings = Some(Box::new(InstanceStrings {
                fixups,
                numeric_ranges,
            }));
        } else if !a.stateless_instance() && m.numeric_ranges.get().is_none() {
            // Concurrent initializers compute identical descriptor-only offsets.
            let _ = m.numeric_ranges.set(a.snapshot_ranges(&[])?);
        }
        a.rebind();
        a.setup_events()?;
        a.prepare_bsim4()?;
        Ok(a)
    }
}

impl OsdiArena {
    // Cache the compact length alongside the callback inputs so ordinary
    // mapped evaluations need not fetch the per-instance ScatterMap.
    fn replace_scatter(&mut self, scatter: Arc<ScatterMap>) -> Arc<ScatterMap> {
        self.active_nodes = scatter.local_to_external.len() as u32;
        std::mem::replace(&mut self.scatter, scatter)
    }

    fn bind_nodes(&mut self) {
        let map = self.storage.ptr::<u32>(self.model().mapping as usize);
        // The validated mapping has one entry per descriptor node. The extra
        // voltage slot following the compact rows always reads zero.
        for (i, &v) in self.scatter.node_mapping.iter().enumerate() {
            // SAFETY: ScatterMap has one entry per descriptor node and the loader checked the
            // extent and alignment of the mapping array.
            unsafe {
                map.add(i)
                    .write(if v == GROUND { self.active_nodes } else { v })
            }
        }
    }

    fn setup_private_model(&mut self, key: &ModelKey) -> Result<()> {
        self.private_builder_model()?;
        let model = self.configured_model.storage.ptr(0);
        let handle = self.callback_handle();
        let status = HostSimParamTable::with_paras(
            f64::from_bits(key.gmin),
            f64::from_bits(key.tnom),
            key.tolerances,
            |paras| {
                // SAFETY: The builder owns this model exclusively. Both parameter and status
                // records live through the synchronous callback.
                setup_status("model", 0, |out| unsafe {
                    (self.model().setup_model)(handle, model, paras, out)
                })
            },
        );
        crate::limiter::check_log(handle)?;
        status?;
        let model = Arc::get_mut(&mut self.configured_model).expect("private model");
        if let Some(set) = self.lib.set_bypass {
            let opts = model.bypass;
            let tol = model.tolerances;
            set(
                SetupCard::new(model),
                f64::from_bits(opts.radius_uv),
                opts.history_free.into(),
                f64::from_bits(tol.reltol),
                f64::from_bits(tol.abstol),
            );
        }
        model.setup_conditions = Some((key.tnom, key.gmin));
        Ok(())
    }

    fn full_report(&mut self) -> Result<PurityReport> {
        self.qualify()?;
        PurityReport::probe(self, 1e-9)
    }

    fn nonfinite_stamp(&self, reason: impl Into<String>) -> OsdiError {
        OsdiError::NonFiniteStamp {
            model: self.model().name.clone(),
            reason: reason.into(),
        }
    }

    fn callback_handle(&self) -> Data {
        if self.probing {
            crate::limiter::probe_handle()
        } else {
            self.storage.ptr(0)
        }
    }

    pub(crate) fn with_probe<T>(
        &mut self,
        probe: impl FnOnce(&mut Self) -> Result<T>,
    ) -> Result<T> {
        let previous = std::mem::replace(&mut self.probing, true);
        let result = probe(self);
        self.probing = previous;
        result
    }

    // Only untouched builder models can be shared before setup.
    fn private_builder_model(&mut self) -> Result<()> {
        if self.configured_model.setup_conditions.is_some() {
            return Err(invalid("model parameters are fixed on a configured model"));
        }
        if Arc::get_mut(&mut self.configured_model).is_none() {
            debug_assert!(self.configured_model.settings.is_empty());
            self.configured_model = OsdiModel::blank(self.model().model_bytes)?;
        }
        Ok(())
    }
    /// Retain immutable setup inputs for new, independently witnessed instances.
    pub fn instance_template(&self) -> InstanceTemplate {
        InstanceTemplate {
            library: self.lib.clone(),
            descriptor: self.id as usize,
            config: self.config,
            entity_seed: self.entity_seed(),
            model: self.configured_model.clone(),
            scatter: self.scatter.clone(),
        }
    }

    /// Immutable model shared by instances of the same configured card.
    pub fn configured_model(&self) -> &Arc<OsdiModel> {
        &self.configured_model
    }
    /// Choose the callback grouping for this arena only. Residual arithmetic
    /// and Taylor eligibility remain independent of grouping.
    pub fn set_batch_policy(&mut self, policy: BatchPolicy) {
        self.config.batch = policy;
    }

    pub fn config(&self) -> OsdiArenaConfig {
        self.config
    }

    fn model(&self) -> &Model {
        &self.lib.models[self.id as usize]
    }
    fn data(&self) -> (Data, Data) {
        (self.storage.ptr(0), self.configured_model.storage.ptr(0))
    }
    pub fn reactive_entries(&self) -> impl Iterator<Item = bool> + '_ {
        self.model().jac.iter().map(|j| j.react_ptr_off != u32::MAX)
    }
    /// TRAL has a voltage radius only. A flow column is safe to reuse
    /// within it only when its resistive and reactive slopes are constant.
    pub fn has_nonlinear_flow_input(&self) -> bool {
        self.scatter.local_is_flow.contains(&true)
            && self.scatter.active_jacobian_indices().any(|k| {
                let col = self.scatter.jacobian[k].1 as usize;
                let entry = &self.model().jac[k];
                self.scatter.local_is_flow[col]
                    && (entry.flags & (JACOBIAN_ENTRY_RESIST | JACOBIAN_ENTRY_RESIST_CONST)
                        == JACOBIAN_ENTRY_RESIST
                        || (entry.react_ptr_off != u32::MAX
                            && entry.flags & JACOBIAN_ENTRY_REACT_CONST == 0))
            })
    }

    /// Conservative test for a nonlinear branch voltage law. A parameterized
    /// gain can also lack the constant-Jacobian flag. Flow unknowns carrying
    /// noise with a current residual are excluded.
    pub fn has_nonlinear_voltage_contribution(&self) -> bool {
        let m = self.model();
        self.scatter.local_is_flow.contains(&true)
            && self.scatter.active_jacobian_indices().any(|k| {
                let entry = &m.jac[k];
                let row = entry.nodes.node_1 as usize;
                m.node_class[row] == crate::SlotClass::Flow
                    && m.flow_residual[row] == FlowResidual::Voltage
                    && entry.flags & (JACOBIAN_ENTRY_RESIST | JACOBIAN_ENTRY_RESIST_CONST)
                        == JACOBIAN_ENTRY_RESIST
            })
    }
    /// Only a flow slot made entirely of voltage equations takes a voltage
    /// residual tolerance. Noise drives and switched V/I laws can also be flows.
    pub fn is_voltage_residual(&self, slot: usize) -> bool {
        let m = self.model();
        self.scatter.local_is_flow.get(slot) == Some(&true)
            && self.scatter.node_mapping.iter().enumerate().all(|(i, &s)| {
                s as usize != slot
                    || (m.node_class[i] == crate::SlotClass::Flow
                        && m.flow_residual[i] == FlowResidual::Voltage)
            })
    }
    /// Descriptor rows with a reactive residual, including charge that depends only on time.
    pub fn reactive_residuals(&self) -> impl Iterator<Item = bool> + '_ {
        self.model()
            .charge_offsets
            .iter()
            .map(|&off| off != u32::MAX)
    }
    /// Dimensionless implicit equations can store a derivative of a
    /// terminal voltage without contributing a plate charge to that terminal.
    pub fn implicit_equation_slots(&self) -> impl Iterator<Item = u32> + '_ {
        self.model()
            .implicit_states
            .iter()
            .map(|&node| self.scatter.node_mapping[node])
            .filter(|&s| {
                self.scatter.slot_class.get(s as usize) == Some(&crate::SlotClass::Internal)
            })
    }

    /// Whether a cached transient stamp needs revalidation at a new time.
    /// Older descriptors have no module flags and a delayed current or slope
    /// can evade every finite purity probe, even with no charge slots.
    /// ZAMS_OSDI_TIME_INDEPENDENT_STAMP=1 covers both residuals, both
    /// Jacobians and the step bound for all models in the library.
    pub fn stamp_may_depend_on_time(&self) -> bool {
        self.model_uses_abstime()
            || self.has_accept()
            || self.has_events()
            || !(self.lib.time_independent_stamp || self.lib.is_pinned_psp103(&self.model().name))
    }

    /// Covers only Q and dQ/dV. Use [Self::stamp_may_depend_on_time] for TRAL.
    pub fn charge_may_depend_on_time(&self) -> bool {
        !self.lib.time_independent_charge
            && self.stamp_may_depend_on_time()
            && (self.reactive_entries().any(|react| react)
                || self.reactive_residuals().any(|react| react))
    }
    /// Whether two pure instances can share an unlimited transient evaluation
    /// at identical compact bias, time and gmin. Compare actual settings,
    /// including given flags, rather than a qualification cache key.
    pub fn same_pure_setup(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.configured_model, &other.configured_model)
            && self.num_states() == 0
            && self.purity_report().purity == crate::Purity::Pure
            && other.purity_report().purity == crate::Purity::Pure
            && self.same_instance_setup(other)
    }

    pub fn entity_seed(&self) -> u32 {
        match &self.transient {
            Transient::Osdi05(runtime) => runtime.entity_seed,
            _ => 0,
        }
    }

    // Only qualification and equivalent-stamp reuse can elide the seed.
    // Templates and replay identities always retain the actual path seed.
    fn qualification_seed(&self) -> u32 {
        if let Some(Some(probe)) = self.configured_model.seed_independent.get()
            && probe.temperature == self.temperature.to_bits()
            && *probe.terminals == self.scatter.terminals
            && same_settings(&probe.settings, &self.settings)
        {
            0
        } else {
            self.entity_seed()
        }
    }

    fn same_instance_setup(&self, other: &Self) -> bool {
        self.qualification_seed() == other.qualification_seed()
            && self.temperature.to_bits() == other.temperature.to_bits()
            && (Arc::ptr_eq(&self.scatter, &other.scatter)
                || (self.scatter.terminals == other.scatter.terminals
                    && self.scatter.node_mapping == other.scatter.node_mapping
                    && self.scatter.collapse_bits == other.scatter.collapse_bits))
            && same_settings(&self.settings, &other.settings)
    }
    pub fn active_nodes(&self) -> usize {
        debug_assert_eq!(
            self.active_nodes as usize,
            self.scatter.local_to_external.len()
        );
        self.active_nodes as usize
    }
    fn prev_solve(&self) -> Buffer {
        self.model().layout.solve[self.current as usize]
    }
    fn input(&self) -> Buffer {
        self.model().layout.solve[(!self.current) as usize]
    }
    pub(crate) fn state_values(&self) -> &[f64] {
        self.storage
            .values(self.model().layout.state[self.current as usize])
    }
    pub(crate) fn restore_state_values(&mut self, values: &[f64]) {
        // Berkeley validates the restored limiter history per lane.
        self.transient.forget_stamp();
        self.restore_state_buffer(self.current, values);
    }

    // A snapshot may have several live siblings. A flag for the last
    // capture alone cannot prove equality against an arbitrary sibling.
    fn commit_buffers(&mut self) {
        if let Transient::BerkeleyBatch { state_epoch, .. } = &mut self.transient {
            let states = self.lib.models[self.id as usize].layout.state;
            let old = self.storage.values(states[self.current as usize]);
            let new = self.storage.values(states[!self.current as usize]);
            if !same_state(old, new) {
                *state_epoch = self.epoch;
            }
        }
        self.current = !self.current;
    }

    fn restore_state_buffer(&mut self, current: bool, values: &[f64]) {
        let state = self.model().layout.state[current as usize];
        self.buffer_mut(state).copy_from_slice(values);
    }

    fn buffer_mut<const STAMP: bool>(&mut self, buffer: Buffer<STAMP>) -> &mut [f64] {
        // Independent scratch writes can outlive a failed batch prefix.
        if !STAMP
            && let Transient::BerkeleyBatch { state_epoch, .. } = &mut self.transient
            && buffer.off
                == self.lib.models[self.id as usize].layout.state[self.current as usize].off
        {
            *state_epoch = 0;
        }
        if let Transient::BerkeleyBatch { hot: Some(h), .. } = &mut self.transient {
            h.before_write(
                buffer,
                &self.lib.models[self.id as usize].layout,
                &self.storage,
                self.current as usize,
            );
        }
        self.storage.values_mut(buffer)
    }
    /// Whether the model descriptor declares a dependence on absolute time.
    pub fn model_uses_abstime(&self) -> bool {
        self.module_flags() & MODULEFLAG_ABSTIME != 0
    }
    /// Validated descriptor flags, or zero for layouts without a flags field.
    pub fn module_flags(&self) -> u32 {
        self.model().module_flags
    }

    /// Whether an accepted transient endpoint must commit native history.
    pub fn has_accept(&self) -> bool {
        self.model().accept.is_some()
    }

    pub fn num_states(&self) -> usize {
        self.model().states
    }

    /// Borrows the active OSDI state buffer without copying it. The slice is
    /// empty for models that declare no states.
    pub fn state_slice(&self) -> &[f64] {
        self.state_values()
    }

    /// Whether rollback needs only OSDI state and voltages. Native outputs
    /// are then scratch, valid until the next evaluation. The Berkeley shim
    /// rejects nonzero trnqsMod and acnqsMod before publishing an instance.
    pub fn stateless_instance(&self) -> bool {
        self.lib.stateless_instance && !self.has_accept() && !self.has_events()
    }
    /// One name per compact voltage slot. Tied or collapsed nodes use the first
    /// descriptor name for that slot. Ground has no compact slot.
    pub fn active_node_names(&self) -> Vec<String> {
        let mut names = Vec::with_capacity(self.active_nodes());
        for (name, &slot) in self.node_names().iter().zip(&self.scatter.node_mapping) {
            if slot as usize == names.len() && slot != GROUND {
                names.push(name.clone());
            }
        }
        names
    }
    pub fn collapsed_pairs(&self) -> &[(u32, u32)] {
        &self.scatter.pairs
    }
    pub fn scatter(&self) -> &ScatterMap {
        &self.scatter
    }
    pub fn node_names(&self) -> &[String] {
        &self.model().nodes
    }
    /// Declare a symmetry established from the device equations: shifting all
    /// named descriptor potentials together leaves every device output invariant
    /// at every bias. Ground, flow unknowns and mixed collapsed slots cannot move.
    pub fn declare_common_mode(&mut self, nodes: &[&str]) -> Result<()> {
        let map = self.scatter();
        if nodes
            .iter()
            .any(|n| !self.node_names().iter().any(|name| name == n))
        {
            return Err(invalid("unknown common-mode potential"));
        }
        let mut shifted = vec![false; self.active_nodes()];
        for (name, &slot) in self.node_names().iter().zip(&map.node_mapping) {
            if nodes.contains(&name.as_str()) {
                if slot == GROUND || map.local_is_flow[slot as usize] {
                    return Err(invalid("ground or flow in common-mode group"));
                }
                shifted[slot as usize] = true;
            }
        }
        if !nodes.is_empty()
            && (map.grounded_terminal
                || self
                    .node_names()
                    .iter()
                    .zip(&map.node_mapping)
                    .any(|(name, &slot)| {
                        slot != GROUND && shifted[slot as usize] && !nodes.contains(&name.as_str())
                    }))
        {
            return Err(invalid(
                "common-mode group conflicts with terminal connections",
            ));
        }
        Arc::make_mut(self.report.as_mut().expect("setup completed")).gauge_slots = shifted
            .iter()
            .enumerate()
            .filter_map(|(i, &shift)| shift.then_some(i))
            .collect();
        Ok(())
    }
    pub fn purity_report(&self) -> &PurityReport {
        self.report.as_deref().expect("setup completed")
    }
    fn access(&mut self, p: Parameter, scope: ParamScope, set: bool) -> Result<Data> {
        let (inst, model) = self.data();
        let flags = if scope == ParamScope::Instance {
            ACCESS_FLAG_INSTANCE
        } else {
            0
        } | if set {
            ACCESS_FLAG_SET
        } else {
            ACCESS_FLAG_READ
        };
        // SAFETY: The descriptor supplies the parameter ID and callback. Both blobs are live and
        // setters operate only on private storage.
        let slot = unsafe { (self.model().access)(inst, model, p.id, flags) };
        let aligned = match p.flags & PARA_TY_MASK {
            PARA_TY_REAL => slot.cast::<f64>().is_aligned(),
            PARA_TY_INT => slot.cast::<i32>().is_aligned(),
            _ => slot.cast::<Data>().is_aligned(),
        };
        if slot.is_null() || !aligned {
            return Err(invalid(format!("invalid access slot for id {}", p.id)));
        }
        {
            let (base, len) = match scope {
                ParamScope::Model => (model, self.model().model_bytes),
                ParamScope::Instance => (inst, self.model().inst_bytes),
            };
            let width = match p.flags & PARA_TY_MASK {
                PARA_TY_REAL => size_of::<f64>(),
                PARA_TY_INT => size_of::<i32>(),
                _ => size_of::<Data>(),
            };
            if slot
                .addr()
                .checked_sub(base.addr())
                .and_then(|off| off.checked_add(width))
                .is_none_or(|end| end > len)
            {
                return Err(invalid(format!(
                    "parameter {} outside configured blob",
                    p.id
                )));
            }
        }
        Ok(slot)
    }
    fn scalar_parameter(&self, scope: ParamScope, name: &str) -> Result<Parameter> {
        let name = if self.is_berkeley_bsim4() {
            match bsim4::alias(name) {
                "$mfactor" => "m",
                "minsd" => "min",
                n => n,
            }
        } else if self.model().name.eq_ignore_ascii_case("bsim4va") {
            bsim4::alias(name)
        } else {
            name
        };
        let lookup = |key: &str| self.model().input_parameter(key);
        // Literal descriptor names take precedence over bracket syntax.
        let p = if let Some(&p) = lookup(name) {
            p
        } else if let Some((base, index)) = name.strip_suffix(']').and_then(|s| s.rsplit_once('['))
            && let Some(&p) = lookup(base)
            && p.len != 0
        {
            if !matches!(index.parse::<u32>(), Ok(i) if i < p.len) {
                return Err(OsdiError::InvalidParamIndex {
                    scope,
                    name: base.into(),
                    index: index.into(),
                    len: p.len,
                });
            }
            // In-range elements still cannot be accessed as scalar slots.
            p
        } else {
            return Err(OsdiError::UnknownParam(name.into()));
        };
        let kind = p.flags & PARA_KIND_MASK;
        if (kind == PARA_KIND_MODEL && scope == ParamScope::Instance) || p.len != 0 {
            return Err(OsdiError::UnsupportedFeature(format!(
                "scope or scalar type for {name}"
            )));
        }
        Ok(p)
    }
    fn parameter(&self, scope: ParamScope, name: &str, ty: u32) -> Result<Parameter> {
        let p = self.scalar_parameter(scope, name)?;
        if p.flags & PARA_TY_MASK != ty {
            return Err(OsdiError::UnsupportedFeature(format!(
                "scope or scalar type for {name}"
            )));
        }
        Ok(p)
    }
    fn read_param(&mut self, scope: ParamScope, name: &str, ty: u32) -> Result<Data> {
        let p = self.parameter(scope, name, ty)?;
        self.access(p, scope, false)
    }
    /// Descriptor index of a scalar real instance parameter, shared by all its aliases.
    pub fn real_instance_param_id(&self, name: &str) -> Result<u32> {
        Ok(self.parameter(ParamScope::Instance, name, PARA_TY_REAL)?.id)
    }
    pub fn get_real_param(&mut self, scope: ParamScope, name: &str) -> Result<f64> {
        // SAFETY: read_param checks the scalar type, non-null slot and alignment. The DSO
        // supplies an initialized real.
        Ok(unsafe {
            self.read_param(scope, name, PARA_TY_REAL)?
                .cast::<f64>()
                .read()
        })
    }
    pub fn get_int_param(&mut self, scope: ParamScope, name: &str) -> Result<i32> {
        // SAFETY: read_param validates the scalar slot and the DSO supplies an initialized
        // integer.
        Ok(unsafe {
            self.read_param(scope, name, PARA_TY_INT)?
                .cast::<i32>()
                .read()
        })
    }
    pub fn get_string_param(&mut self, scope: ParamScope, name: &str) -> Result<String> {
        // SAFETY: read_param validates an aligned scalar string slot. Its initialized pointer
        // may be null.
        let s = unsafe {
            self.read_param(scope, name, PARA_TY_STR)?
                .cast::<*const c_char>()
                .read()
        };
        if s.is_null() {
            return Err(invalid("unset string"));
        }
        // SAFETY: The non-null string is NUL terminated by the DSO and copied before the next
        // callback.
        Ok(unsafe { CStr::from_ptr(s) }.to_string_lossy().into_owned())
    }
    /// Read a scalar real or integer output of the most recent CALC_OP evaluation.
    /// For bsim4va without native outputs, sample the quasi-static terminal
    /// quantities at the last evaluated voltages. See [Self::dc_opvars].
    pub fn get_opvar(&mut self, name: &str) -> Result<f64> {
        if self.epoch != 0 && opvars::vbic_layout(&self.model().name, self.node_names()) {
            let v = self.storage.values(self.prev_solve())[..self.active_nodes()].to_vec();
            return self.vbic_opvars(&v, 0., [name])?[0]
                .ok_or_else(|| OsdiError::UnknownParam(name.into()));
        }
        if self.epoch != 0 && self.bsim4_without_outputs() {
            let v = self.storage.values(self.prev_solve())[..self.active_nodes()].to_vec();
            return self.bsim4_opvars(&v, 0., [name])?[0]
                .ok_or_else(|| OsdiError::UnknownParam(name.into()));
        }
        let key = name.to_ascii_lowercase();
        let Some(&p) = self.model().outputs.get(&key) else {
            if self.model().psp_pins {
                return self.psp_pin_current(&key);
            }
            return Err(OsdiError::UnknownParam(name.into()));
        };
        if p.len != 0 {
            return Err(OsdiError::UnsupportedFeature(format!(
                "expected scalar opvar {name}"
            )));
        }
        let slot = self.access(p, ParamScope::Instance, false)?;
        match p.flags & PARA_TY_MASK {
            // SAFETY: access validated the aligned slot and the descriptor identifies an
            // initialized real output.
            PARA_TY_REAL => Ok(unsafe { slot.cast::<f64>().read() }),
            // SAFETY: The validated scalar output slot contains an integer of the declared ABI
            // type.
            PARA_TY_INT => Ok(f64::from(unsafe { slot.cast::<i32>().read() })),
            _ => Err(OsdiError::UnsupportedFeature(format!(
                "expected numeric opvar {name}"
            ))),
        }
    }

    /// Evaluate all requested outputs once at a frozen DC bias. An absent output
    /// (including a name used only by a model parameter) has no table entry.
    /// For bsim4va without native outputs this includes signed terminal currents
    /// and charges, Vgs/Vds/Vbs/Vbd, gm/gds/gmbs and Cgg/Cgd/Cgs/Cgb from the
    /// low-frequency terminal admittance. Internal Vth and Vdsat are unavailable.
    pub fn dc_opvars<const N: usize>(
        &mut self,
        v: &[f64],
        names: [&str; N],
    ) -> Result<[Option<f64>; N]> {
        self.read_opvars(v, None, names, true)
    }

    /// Instantaneous operating-point outputs at a frozen bias and sample time.
    /// A time selects transient laws. Use SavedBias::Dc for a saved DC row.
    /// MOS pin currents are positive into the device.
    pub fn opvars_at<const N: usize>(
        &mut self,
        v: &[f64],
        bias: impl Into<SavedBias>,
        names: [&str; N],
    ) -> Result<[Option<f64>; N]> {
        self.read_opvars(v, Some(bias.into()), names, true)
    }

    /// The inspector treats unavailable and non-finite scalar outputs alike.
    /// Keep the strict DC table's existing error on a non-finite result.
    pub fn info_opvars<const N: usize>(
        &mut self,
        v: &[f64],
        names: [&str; N],
    ) -> Result<[Option<f64>; N]> {
        self.read_opvars(v, None, names, false)
    }

    fn read_opvars<const N: usize>(
        &mut self,
        v: &[f64],
        saved: Option<SavedBias>,
        names: [&str; N],
        strict: bool,
    ) -> Result<[Option<f64>; N]> {
        let (time, flags) = match saved {
            Some(SavedBias::Tran(t)) => (t, ANALYSIS_TRAN),
            Some(SavedBias::Dc) | None => (0., ANALYSIS_DC | ANALYSIS_STATIC),
        };
        if self.bsim4_without_outputs() {
            return self.bsim4_opvars(v, time, names);
        }
        if opvars::vbic_layout(&self.model().name, self.node_names()) {
            return self.vbic_opvars(v, time, names);
        }
        let pins = crate::mos::PIN_CURRENTS;
        let psp = saved.is_some() && self.model().psp_pins;
        let currents = if !psp
            && names
                .iter()
                .any(|name| pins.contains(name) && !self.model().outputs.contains_key(*name))
            && self.lib.mos_roles(&self.model().name).is_ok()
        {
            Some(self.mos_currents(v, time, flags)?)
        } else {
            None
        };
        let image = self.snapshot();
        let result = (|| {
            self.eval(v, time, flags)?;
            let mut values = [None; N];
            for (dst, name) in values.iter_mut().zip(names) {
                let key = name.to_ascii_lowercase();
                if self.model().outputs.contains_key(&key) || (psp && pins.contains(&key.as_str()))
                {
                    let value = self.get_opvar(name)?;
                    if value.is_finite() {
                        *dst = Some(value);
                    } else if strict {
                        return Err(invalid(format!("non-finite opvar {name}")));
                    }
                } else if let Some(i) = pins.iter().position(|&s| s == name) {
                    *dst = currents.map(|pins| pins[i]);
                }
            }
            Ok(values)
        })();
        self.restore(&image)?;
        result
    }

    fn snapshot_ranges(
        &self,
        fixups: &[(usize, *mut c_char)],
    ) -> Result<Vec<std::ops::Range<usize>>> {
        let mut ranges = Vec::new();
        let mut holes: Vec<_> = self
            .jacobian_pointers()
            .map(|(offset, _)| offset)
            .chain(fixups.iter().map(|p| p.0))
            .collect();
        holes.sort_unstable();
        let mut start = 0;
        for offset in holes {
            if offset < start {
                return Err(OsdiError::LayoutMismatch(
                    "overlapping pointer slots".into(),
                ));
            }
            if start < offset {
                ranges.push(start..offset);
            }
            start = offset + size_of::<Data>();
        }
        ranges.push(start..self.model().inst_bytes);
        Ok(ranges)
    }
    // The descriptor supplies the offsets. Only their targets are arena-local.
    fn jacobian_pointers(&self) -> impl Iterator<Item = (usize, *mut f64)> + '_ {
        let m = self.model();
        let l = &m.layout;
        let jr = self.storage.buffer_ptr(l.jac[0]);
        let jq = if self.combined {
            jr
        } else {
            self.storage.buffer_ptr(l.jac[1])
        };
        let resist = (0..m.jac.len() - 2 * m.events.delays.len()).map(move |i| {
            (
                m.resist as usize + i * size_of::<Data>(),
                jr.wrapping_add(i),
            )
        });
        let react = m
            .jac
            .iter()
            .enumerate()
            .filter(|(_, j)| j.react_ptr_off != u32::MAX)
            .map(move |(i, j)| (j.react_ptr_off as usize, jq.wrapping_add(i)));
        resist.chain(react)
    }

    fn rebind(&mut self) {
        self.transient.forget_stamp();
        self.jacobian_pointers()
            // SAFETY: Loader-checked pointer slots are inside this instance. Their targets are
            // stable entries of the current stamp buffers.
            .for_each(|(off, p)| unsafe { self.storage.ptr::<*mut f64>(off).write(p) });
        if let Some(strings) = &self.strings {
            for &(off, p) in &strings.fixups {
                // SAFETY: Setup saved only aligned, in-bounds slots whose strings remain live
                // for the instance lifetime.
                unsafe { self.storage.ptr::<*mut c_char>(off).write(p) }
            }
        }
    }
    pub fn snapshot(&self) -> OsdiStateSnapshot {
        let mut image = StateImage::default();
        self.capture(&mut image);
        let owner = self.owner.get_or_init(Default::default).clone();
        OsdiStateSnapshot(Snapshot::Shared(Arc::new((owner, image))))
    }

    /// Capture history for replay with a caller-supplied bias. For stateless
    /// instances the next evaluation overwrites the voltage scratch and
    /// restore invalidates the chord. Other models need the full image.
    pub fn snapshot_states(&self) -> OsdiStateSnapshot {
        let owner = self.owner.get_or_init(Default::default).clone();
        if self.num_states() == 12 && self.stateless_instance() && self.is_berkeley_bsim4() {
            return OsdiStateSnapshot(Snapshot::Limiter(Box::new(LimiterImage {
                owner,
                epoch: self.epoch,
                state_epoch: self.transient.state_epoch(),
                values: self.state_values().try_into().unwrap(),
            })));
        }
        let mut image = StateImage::default();
        self.capture_states(&mut image);
        OsdiStateSnapshot(Snapshot::Shared(Arc::new((owner, image))))
    }

    /// Refresh a replay image, reusing its buffers when no clone holds them.
    pub fn snapshot_states_into(&self, dest: &mut OsdiStateSnapshot) {
        if self.owns(dest) {
            match &mut dest.0 {
                Snapshot::Limiter(image) => {
                    let epoch = self.transient.state_epoch();
                    if epoch == 0 || image.state_epoch != epoch {
                        image.values.copy_from_slice(self.state_values());
                        image.state_epoch = epoch;
                    }
                    image.epoch = self.epoch;
                    return;
                }
                Snapshot::Shared(saved) => {
                    let image = &saved.1;
                    if self.epoch == image.epoch
                        && image.prev_solve.is_empty()
                        && image.state_epoch != 0
                        && self.transient.state_epoch() == image.state_epoch
                    {
                        return;
                    }
                    if let Some((_, image)) = Arc::get_mut(saved) {
                        self.capture_states(image);
                        return;
                    }
                }
            }
        }
        *dest = self.snapshot_states();
    }

    fn capture_states(&self, image: &mut StateImage) {
        if self.stateless_instance() {
            image.epoch = self.epoch;
            // Only fresh images and this arena's owned destinations enter
            // here. The qualification scratch used by capture can be shared.
            if !self.state_matches(image) {
                image.state_values.clear();
                image.state_values.extend_from_slice(self.state_values());
            }
            image.state_epoch = self.transient.state_epoch();
            image.prev_solve.clear();
            image.inst_bytes.clear();
        } else {
            self.capture(image);
        }
    }

    fn capture(&self, image: &mut StateImage) {
        image.pending = None;
        if let Transient::Osdi05(runtime) = &self.transient {
            image.events.clone_from(&runtime.events);
        }
        image.state_epoch = self.transient.state_epoch();
        if let Transient::Osdi05(runtime) = &self.transient
            && let Some(step) = runtime.pending
        {
            let prev = self.model().layout.state[!self.current as usize];
            image.pending = Some(Box::new((step, self.storage.values(prev).to_vec())));
        }
        image.epoch = self.epoch;
        image.state_values.clear();
        image.state_values.extend_from_slice(self.state_values());
        let mut solve = self.storage.values(self.prev_solve());
        if self.stateless_instance() {
            // The extra ground sentinel is always zero, even after a swap.
            solve = &solve[..self.model().nodes.len()];
        }
        image.prev_solve.clear();
        image.prev_solve.extend_from_slice(solve);
        let bytes = &mut image.inst_bytes;
        bytes.clear();
        if self.stateless_instance() {
            return;
        }
        bytes.resize(self.model().inst_bytes, MaybeUninit::new(0));
        let ranges = match &self.strings {
            Some(strings) => &strings.numeric_ranges,
            None => self.model().numeric_ranges.get().expect("setup completed"),
        };
        for r in ranges {
            // SAFETY: snapshot_ranges excludes pointer slots and stays within inst_bytes. The
            // separate MaybeUninit destination also covers any padding.
            unsafe {
                ptr::copy_nonoverlapping(
                    self.storage.ptr(r.start),
                    bytes.as_mut_ptr().add(r.start),
                    r.len(),
                )
            }
        }
    }
    fn owns(&self, image: &OsdiStateSnapshot) -> bool {
        self.owner
            .get()
            .is_some_and(|id| Arc::ptr_eq(id, image.owner()))
    }

    /// Whether this bank was captured from this arena.
    pub fn owns_bypass(&self, saved: &OsdiBypassSnapshot) -> bool {
        self.owner
            .get()
            .is_some_and(|id| Arc::ptr_eq(id, &saved.owner))
    }

    /// The batch adapter negotiated overwrite and the host MX reference layout.
    pub fn has_mx_hot(&self) -> bool {
        self.lib.mx_hot && self.is_berkeley_bsim4()
    }

    /// The adapter explicitly declares an initialized, pointer-free reference.
    pub fn has_mx_bypass_layout(&self) -> bool {
        self.lib.bypass_words != 0
            && self.stateless_instance()
            && self.num_states() == 12
            && self.is_berkeley_bsim4()
    }

    /// A Taylor hit can retain the original von. Re-evaluating the model
    /// at the endpoint would replace it with a different limiter history.
    pub fn import_mx_limiters(
        &mut self,
        bank: &mut OsdiBypassSnapshot,
        values: &[f64],
    ) -> Result<()> {
        if !self.owns_bypass(bank)
            || !self.has_mx_bypass_layout()
            || values.len() != self.num_states()
            || values.iter().any(|v| !v.is_finite())
        {
            return Err(invalid("incompatible adapter limiter image"));
        }
        self.issue_epoch()?;
        self.restore_state_values(values);
        if let Some(h) = &mut bank.hot {
            h.rebind_generation(self.epoch);
        }
        Ok(())
    }

    /// Copy the declared pointer-free reference without disturbing a live batch.
    pub fn capture_bypass(&self) -> Option<OsdiBypassSnapshot> {
        let words = self.lib.bypass_words;
        if words == 0 {
            return None;
        }
        let Transient::BerkeleyBatch {
            reset_bypass,
            bits,
            hot,
            ..
        } = &self.transient
        else {
            return None;
        };
        let offset = self.lib.bypass_offset;
        let anchor: Buffer = Buffer {
            off: offset,
            len: words,
        };
        Some(OsdiBypassSnapshot {
            owner: self.owner.get().expect("Berkeley bank identity").clone(),
            offset,
            words,
            reset_bypass: *reset_bypass,
            bits: *bits,
            reference: if *reset_bypass {
                Vec::new()
            } else {
                self.storage
                    .values(anchor)
                    .iter()
                    .map(|v| v.to_bits())
                    .collect()
            },
            hot: hot
                .as_ref()
                .map(|h| Box::new(mx_hot::Snapshot::capture(self, h))),
        })
    }

    /// Restore after limiter history. Foreign and missing banks start cold.
    /// Profiling and stamp clocks continue across branches.
    pub fn restore_bypass(&mut self, saved: Option<&OsdiBypassSnapshot>) {
        let Some(saved) = saved.filter(|s| {
            self.owns_bypass(s)
                && self.lib.bypass_offset == s.offset
                && self.lib.bypass_words == s.words
                && !s.reset_bypass
        }) else {
            self.reset_bypass();
            return;
        };
        self.transient.forget_stamp();
        let anchor: Buffer = Buffer {
            off: saved.offset,
            len: saved.words,
        };
        for (dst, &bits) in self
            .storage
            .values_mut(anchor)
            .iter_mut()
            .zip(&saved.reference)
        {
            *dst = f64::from_bits(bits);
        }
        let mirror = saved.hot.as_ref().map(|h| Box::new(h.restore(self)));
        let Transient::BerkeleyBatch {
            reset_bypass,
            bits,
            hot,
            ..
        } = self.berkeley()
        else {
            unreachable!()
        };
        *reset_bypass = false;
        *bits = saved.bits;
        *hot = mirror;
    }

    /// Discard Taylor references when abandoning a trajectory. Unlike a
    /// limiter-only restore, this also forces EVAL_RESET_BYPASS on the next
    /// MX or AX batch. Keep accumulated hit counts for profiling.
    pub fn reset_bypass(&mut self) {
        if let Transient::BerkeleyBatch {
            reset_bypass,
            history,
            bits,
            hot,
            ..
        } = &mut self.transient
        {
            *reset_bypass = true;
            history.invalidate();
            *bits = 0;
            if let Some(h) = hot {
                h.invalidate_anchor();
            }
        }
    }

    pub fn restore(&mut self, image: &OsdiStateSnapshot) -> Result<()> {
        if !self.owns(image) {
            return Err(OsdiError::LayoutMismatch(
                "snapshot belongs to another arena".into(),
            ));
        }
        match &image.0 {
            Snapshot::Shared(saved) => self.restore_image(&saved.1),
            Snapshot::Limiter(saved) => {
                self.transient.forget_stamp();
                if saved.state_epoch == 0 || self.transient.state_epoch() != saved.state_epoch {
                    self.restore_state_buffer(self.current, &saved.values);
                }
                if let Transient::BerkeleyBatch { state_epoch, .. } = &mut self.transient {
                    *state_epoch = saved.state_epoch;
                }
                self.epoch = saved.epoch;
            }
        }
        Ok(())
    }

    /// Whether this lane's limiter words differ from its saved image.
    /// Foreign images always count as dirty. This does not compare voltage
    /// scratch, native instance data or the evaluation epoch.
    pub fn limiter_dirty(&self, saved: &OsdiStateSnapshot) -> bool {
        !self.owns(saved)
            || ((saved.state_epoch() == 0 || self.transient.state_epoch() != saved.state_epoch())
                && !same_state(self.state_values(), saved.state_values()))
    }

    /// Pack one chunk's limiter differences in iteration order, low bit first.
    /// Panics for more than 64 lanes. A clean bit only covers state words.
    pub fn limiter_dirty_mask<'a>(
        lanes: impl IntoIterator<Item = (&'a Self, &'a OsdiStateSnapshot)>,
    ) -> u64 {
        let mut mask = 0;
        for (i, (arena, saved)) in lanes.into_iter().enumerate() {
            assert!(i < 64, "limiter mask exceeds 64 lanes");
            mask |= u64::from(arena.limiter_dirty(saved)) << i;
        }
        mask
    }

    fn state_matches(&self, image: &StateImage) -> bool {
        // A branch can return to the saved bits via a different evaluation.
        (image.state_epoch != 0 && self.transient.state_epoch() == image.state_epoch)
            || same_state(self.state_values(), &image.state_values)
    }

    fn restore_limiter(&mut self, image: &StateImage) {
        if !image.state_values.is_empty() && !self.state_matches(image) {
            self.restore_state_buffer(self.current, &image.state_values);
        }
        if let Transient::BerkeleyBatch { state_epoch, .. } = &mut self.transient {
            *state_epoch = image.state_epoch;
        }
        self.epoch = image.epoch;
    }

    // Both callers use an image captured from this arena.
    fn restore_image(&mut self, image: &StateImage) {
        // The live JR/JQ slots are scratch. Rebuild them on the next Newton call,
        // even when a state-only image matches the current limiter epoch.
        self.transient.forget_stamp();
        if matches!(self.transient, Transient::Chord(..)) {
            self.transient = Transient::Idle;
        }
        // A state-only restore can leave voltage scratch from another bias
        // at this epoch. A subsequent full restore still has to replace it.
        if self.stateless_instance() {
            if image.prev_solve.is_empty() {
                self.restore_limiter(image);
                return;
            }
        } else if self.epoch == image.epoch {
            return;
        }
        if !image.inst_bytes.is_empty() {
            // SAFETY: The same-arena snapshot holds exactly inst_bytes of possibly uninitialized
            // data, disjoint from the destination. rebind restores pointers before use.
            unsafe {
                ptr::copy_nonoverlapping(
                    image.inst_bytes.as_ptr(),
                    self.storage.ptr(0),
                    image.inst_bytes.len(),
                );
            }
            self.rebind();
        }
        self.storage.values_mut(self.prev_solve())[..image.prev_solve.len()]
            .copy_from_slice(&image.prev_solve);
        if let Transient::Osdi05(runtime) = &mut self.transient {
            runtime.events.clone_from(&image.events);
            runtime.pending = image.pending.as_deref().map(|(info, _)| *info);
            if let Some((_, values)) = image.pending.as_deref() {
                self.restore_state_buffer(!self.current, values);
            }
        }
        // A checkpoint can cross branches and omits stateless native scratch.
        if !image.prev_solve.is_empty() {
            self.reset_bypass();
        }
        self.restore_limiter(image);
    }

    // Qualification and transient noise need only the native source densities.
    // No small-signal transfer matrix is requested or returned here.
    pub(crate) fn prepare_noise_sources(&mut self, bias: &[f64], time: f64) -> Result<()> {
        self.eval_mode(
            bias,
            time,
            ANALYSIS_NOISE | CALC_NOISE,
            self.gmin,
            EvalMode::NoiseSources,
        )?;
        Ok(())
    }

    fn load_native_densities(
        &self,
        hz: f64,
        psd: &mut [f64],
        log_density: &mut Vec<f64>,
    ) -> Result<()> {
        let desc = self.model();
        if psd.len() != desc.noise_sources.len() {
            return Err(invalid("noise output length mismatch"));
        }
        psd.fill(f64::NAN);
        let (inst, model) = self.data();
        // SAFETY: The loaded ABI selects the signature. Each output covers all noise sources and
        // both native blobs remain live.
        unsafe {
            if let Some(load) = desc.load_noise03 {
                log_density.resize(psd.len(), 0.);
                load(inst, model, hz, psd.as_mut_ptr(), log_density.as_mut_ptr());
            } else if let Some(load) = desc.load_noise04 {
                load(inst, model, hz, psd.as_mut_ptr());
            } else {
                return Err(invalid("missing noise density callback"));
            }
        }
        Ok(())
    }

    fn flow_noise_multiplier(&mut self) -> Result<f64> {
        let desc = self.model();
        if !desc
            .noise_nodes
            .iter()
            .any(|&i| desc.node_class[i] == crate::SlotClass::Flow)
            || !desc.params.contains_key("$mfactor")
        {
            return Ok(1.);
        }
        // Read the effective instance value, including aliases and model defaults.
        // A model's own M or MULT can have entirely different noise equations.
        let m = self.get_real_param(ParamScope::Instance, "$mfactor")?;
        if !m.is_finite() || m <= 0. {
            return Err(invalid(format!("invalid noise $mfactor {m}")));
        }
        Ok(m)
    }

    fn load_densities(
        &mut self,
        hz: f64,
        psd: &mut [f64],
        log_density: &mut Vec<f64>,
    ) -> Result<()> {
        let copies = self.flow_noise_multiplier()?;
        self.load_scaled_densities(hz, psd, log_density, copies)
    }

    fn load_scaled_densities(
        &self,
        hz: f64,
        psd: &mut [f64],
        log_density: &mut Vec<f64>,
        copies: f64,
    ) -> Result<()> {
        self.load_native_densities(hz, psd, log_density)?;
        let desc = self.model();
        for (source, p) in psd.iter_mut().enumerate() {
            // A typed power law can sign flicker with branch current.
            // A sampled spectrum without a law must itself be nonnegative.
            if desc.load_noise_params.is_some()
                && desc.noise.get(source).is_some_and(|entry| {
                    matches!(entry.transfer, crate::noise::NoiseTransfer::Flicker)
                })
                || (desc.name.eq_ignore_ascii_case("r3_cmc")
                    && desc.noise_sources[source].0 == "body 1/f noise")
            {
                // Keep the native sign bit on zero for bitwise noise replay.
                if *p < 0. {
                    *p = -*p;
                }
            }
            if copies != 1. && *p > 0. {
                use crate::SlotClass::Flow;
                let pair = desc.noise_sources[source].1;
                // Use descriptor rows before collapse. Only ground has no class.
                let class = |n: u32| desc.node_class.get(n as usize).copied();
                match (class(pair.node_1), class(pair.node_2)) {
                    // A flow unknown can constrain voltage (V <+ noise)
                    // or carry a sensed current (e.g. PSP's NOII). OpenVAF
                    // already returns S/m for a voltage residual. Only a
                    // current residual needs m*S converted to S/m.
                    (Some(Flow), None | Some(Flow)) | (None, Some(Flow)) => {
                        let residual = |n: u32| desc.flow_residual.get(n as usize).copied();
                        let a = residual(pair.node_1);
                        let b = residual(pair.node_2);
                        if let Some(row) = [pair.node_1, pair.node_2]
                            .into_iter()
                            .find(|&n| residual(n) == Some(FlowResidual::Ambiguous))
                        {
                            // Setup probes only validate the native density. A real
                            // noise request cannot guess between S/m and m*S.
                            if !self.probing {
                                return Err(OsdiError::UnsupportedFeature(format!(
                                    "{} noise on {} has ambiguous voltage/current residual units for $mfactor",
                                    desc.name, desc.nodes[row as usize]
                                )));
                            }
                        } else if a.zip(b).is_some_and(|(x, y)| x != y) {
                            return Err(OsdiError::UnsupportedFeature(format!(
                                "noise source {source} mixes voltage and current residuals with $mfactor"
                            )));
                        } else if a.or(b) == Some(FlowResidual::Current) {
                            *p = *p / copies / copies;
                        }
                    }
                    // A single PSD cannot scale the two endpoints differently.
                    (Some(Flow), _) | (_, Some(Flow)) => {
                        return Err(OsdiError::UnsupportedFeature(format!(
                            "noise source {source} mixes flow and potential rows with $mfactor"
                        )));
                    }
                    _ => {}
                }
            }
            if !p.is_finite() || *p < 0. {
                return Err(OsdiError::NoiseDensity(format!(
                    "noise source {source} at {hz} Hz has PSD {p}"
                )));
            }
        }
        Ok(())
    }

    /// Number of density values recorded per frequency in a noise tape.
    pub fn noise_source_count(&self) -> usize {
        self.model().noise_sources.len()
    }

    /// Record a nonempty, strictly increasing grid of finite, positive frequencies
    /// in Hz at one DC operating point. Native pointers and
    /// mutable arena state never escape into the tape or its frequency workers.
    pub fn noise_tape<'g>(
        &mut self,
        bias: &[f64],
        grid: &'g [f64],
    ) -> Result<crate::NoiseTape<'g>> {
        crate::noise::validate_frequency_grid(grid)?;
        self.model().require_noise_power()?;
        let row = |n| {
            if n == GROUND {
                Ok(GROUND)
            } else {
                self.scatter.external_node(n as usize)
            }
        };
        let sources = self
            .model()
            .noise_sources
            .iter()
            .map(|(name, pair)| Ok((name.clone(), row(pair.node_1)?, row(pair.node_2)?)))
            .collect::<Result<Vec<_>>>()?;
        let len = grid
            .len()
            .checked_mul(sources.len())
            .ok_or_else(|| invalid("noise tape size overflow"))?;
        let mut densities = Vec::new();
        densities
            .try_reserve_exact(len)
            .map_err(|e| invalid(e.to_string()))?;
        densities.resize(len, 0.);
        let mut drain_gate = None;
        // BSIM4 can supply a coherent drive separately from the scalar sources.
        if !sources.is_empty() || self.is_berkeley_bsim4() {
            let image = self.snapshot();
            let result = (|| {
                self.eval(bias, 0., ANALYSIS_NOISE | CALC_NOISE)?;
                drain_gate = self.drain_gate()?;
                if !sources.is_empty() {
                    let copies = self.flow_noise_multiplier()?;
                    let mut log_density = Vec::new();
                    for (&hz, block) in grid.iter().zip(densities.chunks_exact_mut(sources.len())) {
                        self.load_scaled_densities(hz, block, &mut log_density, copies)?;
                    }
                }
                Ok(())
            })();
            self.restore(&image)?;
            result?;
        }
        // Native b4noi.c uses N_GAIN for 1/f, which does not stamp RF
        // covariance. ngspice osdinoise.c stamps every Verilog-A injection.
        let model_flicker = self
            .is_berkeley_bsim4()
            .then(|| {
                self.model()
                    .noise
                    .iter()
                    .position(|s| matches!(s.transfer, crate::noise::NoiseTransfer::Flicker))
            })
            .flatten();
        Ok(crate::NoiseTape {
            drain_gate,
            model_flicker,
            grid,
            sources,
            densities,
        })
    }

    /// One-sided spectra between circuit equation rows, including internal flow rows.
    pub fn spectral_noise(&mut self, bias: &[f64], hz: f64) -> Result<Vec<(u32, u32, f64)>> {
        let grid = [hz];
        let tape = self.noise_tape(bias, &grid)?;
        if tape.drain_gate.is_some() {
            return Err(OsdiError::UnsupportedFeature(
                "use noise_tape for coherent spectra".into(),
            ));
        }
        Ok(tape
            .sources()
            .iter()
            .zip(tape.densities(0).unwrap())
            .map(|((_, p, n), &psd)| (*p, *n, psd))
            .collect())
    }

    /// Only the pinned global geometry card uses the dedicated EFO/EFEDGEO
    /// laws. Local geometry uses the descriptor's typed flicker parameters.
    pub fn supports_psp_flicker(&mut self) -> Result<bool> {
        Ok(self.lib.is_pinned_psp103(&self.model().name)
            && self.get_int_param(ParamScope::Model, "swgeo")? == 1)
    }

    /// A complete set of typed flicker laws with KCL terminals.
    pub fn supports_power_laws(&self) -> bool {
        let m = self.model();
        m.load_noise_params.is_some()
            && m.noise.iter().all(|s| match s.transfer {
                crate::noise::NoiseTransfer::Flicker => m.kcl(s),
                crate::noise::NoiseTransfer::Kcl | crate::noise::NoiseTransfer::PspNoii => true,
                _ => false,
            })
    }

    pub fn supports_clocked_noise(&self) -> bool {
        use crate::noise::NoiseTransfer::*;
        let m = self.model();
        m.typed_noise
            && !self.lib.is_pinned_psp103(&m.name)
            && !self.supports_bsim4_noise()
            && m.noise.iter().all(|s| match s.transfer {
                Flicker | Colored => m.kcl(s),
                Kcl | PspNoii => true,
                _ => false,
            })
    }

    /// Verify from the descriptor that every noise law is white at every bias.
    pub fn require_white_noise_declarations(&self) -> Result<()> {
        match self.model().noise_capability() {
            crate::NoiseCapability::WhiteOnly => Ok(()),
            crate::NoiseCapability::Unknown => Err(OsdiError::UnsupportedFeature(
                "untyped OSDI noise descriptor".into(),
            )),
            crate::NoiseCapability::Colored => Err(OsdiError::UnsupportedFeature(
                "declared 1/f or colored OSDI noise source".into(),
            )),
        }
    }

    /// Spectral support of the configured instance. For the pinned PSP103
    /// global geometry model, both flicker powers are homogeneous in the
    /// three channel and three edge fluctuation coefficients at every bias.
    /// The pinned BSIM4 FNOIMOD=0 law vanishes for KF=0.
    pub fn noise_capability(&mut self) -> crate::NoiseCapability {
        if self.bsim4_flicker_disabled() {
            return crate::NoiseCapability::WhiteOnly;
        }
        let declared = self.model().noise_capability();
        if declared == crate::NoiseCapability::Colored
            && matches!(self.supports_psp_flicker(), Ok(true))
            && [
                "nfalw",
                "nfblw",
                "nfclw",
                "nfaedgelw",
                "nfbedgelw",
                "nfcedgelw",
            ]
            .iter()
            .all(|key| matches!(self.get_real_param(ParamScope::Model, key), Ok(v) if v == 0.))
        {
            crate::NoiseCapability::WhiteOnly
        } else {
            declared
        }
    }

    /// Load one-sided white spectra at a frozen bias. Restore native history
    /// on both success and failure so sampling never advances a transient.
    pub fn white_noise(&mut self, v: &[f64], time: f64) -> Result<crate::WhiteNoiseSample> {
        self.sample_noise(v, time, false, None)
    }

    /// Bind the transient interpretation of PSP103's private NOII flow
    /// before the first draw, including when resuming inside a noise cell.
    pub fn enable_clocked_gate_noise(&mut self) {
        self.enable_clocked_gate_noise_at(0.);
    }

    /// Specify the minimum resolved transient step for the private gate pole.
    pub fn enable_clocked_gate_noise_at(&mut self, min_step: f64) {
        if self.psp_noise_branch().is_some() {
            // Only the disabled setting gives a bias-independent shunt.
            let disabled = matches!(self.get_int_param(ParamScope::Model, "swign"), Ok(0));
            self.psp_stamp = PspStamp::Clocked;
            // Round the step down to a power of two for a conservative
            // bound that fits beside the arena policy. Zero disables it.
            self.gate_step_exponent = if disabled && min_step > 0. && min_step.is_normal() {
                (min_step.to_bits() >> 52) as u16
            } else {
                0
            };
        }
    }

    pub fn clocked_noise(
        &mut self,
        v: &[f64],
        time: f64,
        low: f64,
        high: f64,
    ) -> Result<crate::WhiteNoiseSample> {
        if !(low > 0. && low <= high && high.is_finite()) {
            return Err(invalid("invalid transient noise band"));
        }
        self.sample_noise(v, time, false, Some((low, high)))
    }

    /// Frequency-domain adjoints already include internal flow equations.
    pub fn periodic_noise(&mut self, v: &[f64], time: f64) -> Result<crate::WhiteNoiseSample> {
        self.check_small_signal()?;
        self.sample_noise(v, time, true, None)
    }

    fn sample_noise(
        &mut self,
        v: &[f64],
        time: f64,
        spectral: bool,
        band: Option<(f64, f64)>,
    ) -> Result<crate::WhiteNoiseSample> {
        let desc = self.model();
        desc.require_noise_power()?;
        if !desc.noise_sources.is_empty() && !desc.typed_noise {
            return Err(OsdiError::UnsupportedFeature(
                "white noise requires OSDI 0.4 noise types".into(),
            ));
        }
        if desc.noise.is_empty() {
            return Ok(crate::WhiteNoiseSample::default());
        }
        let mut density = vec![0.; desc.noise_sources.len()];
        let image = self.snapshot();
        let sample = (|| {
            self.prepare_noise_sources(v, time)?;
            let mut logs = Vec::new();
            self.load_densities(1., &mut density, &mut logs)?;
            // A sampled PSD cannot establish that a colored spectrum vanishes
            // between samples. Typed flicker has the law power / Hz^exponent.
            let generic = !self.supports_bsim4_noise() && !self.supports_psp_flicker()?;
            let desc = self.model();
            let params = desc.load_noise_params.map(|load| {
                let mut power = vec![f64::NAN; density.len()];
                let mut exponent = vec![f64::NAN; density.len()];
                let (inst, model) = self.data();
                // SAFETY: The live instance and model match this callback. The two
                // distinct output buffers each span every descriptor noise source.
                unsafe { load(inst, model, power.as_mut_ptr(), exponent.as_mut_ptr()) };
                (power, exponent)
            });
            let mut sample = crate::WhiteNoiseSample::from_density(
                desc,
                &self.scatter,
                (!spectral).then(|| self.storage.values(self.model().layout.jac[0])),
                &density,
                generic,
                params.as_ref().map(|(p, e)| (p.as_slice(), e.as_slice())),
            )?;
            if let Some((_, exponents)) = params {
                sample.bsim4_channel = self.bsim4_channel_noise(&density, &exponents)?;
            }
            sample.drain_gate = self.drain_gate()?;
            if self.psp_stamp == PspStamp::Clocked
                && band.is_some()
                && let Some((noi, flow)) = self.psp_noise_branch()
            {
                // PSP stamps S_igig = nt / mig, G_NOI = 1 / mig. Drive the
                // private flow equation with the normalized draw. Do not
                // freeze the bias-dependent projection onto NOI, DI and SI.
                for source in &mut sample.sources {
                    if matches!(
                        self.model().noise[source.descriptor_index].transfer,
                        crate::noise::NoiseTransfer::PspNoii
                    ) && source.density > 0.
                    {
                        let conductance = self.noi_conductance(noi)?;
                        source.density /= conductance;
                        source.rows.clear();
                        source.rows.push((self.scatter.local_to_external[flow], 1.));
                    }
                }
            }
            if let Some((low, high)) = band {
                let desc = self.model();
                use crate::noise::NoiseTransfer::*;
                let row = |n| {
                    if n == GROUND {
                        Ok(GROUND)
                    } else {
                        self.scatter.external_node(n as usize)
                    }
                };
                let mut indices = Vec::new();
                for s in &desc.noise {
                    if matches!(s.transfer, Colored)
                        || (matches!(s.transfer, Flicker) && desc.load_noise_params.is_none())
                    {
                        indices.push(s.index);
                        sample.tables.push((
                            row(s.nodes.node_1)?,
                            row(s.nodes.node_2)?,
                            Vec::new(),
                        ));
                    }
                }
                self.load_densities(high, &mut density, &mut logs)?;
                let mut f = low;
                loop {
                    self.load_densities(f, &mut density, &mut logs)?;
                    for (table, &i) in sample.tables.iter_mut().zip(&indices) {
                        table.2.push(density[i]);
                    }
                    if indices.is_empty() || f >= high / 4. {
                        break;
                    }
                    f = (f * 10f64.sqrt()).min(high / 4.);
                }
            }
            if !spectral && band.is_none() && sample.drain_gate.is_some() {
                return Err(OsdiError::UnsupportedFeature(
                    "TNOIMOD=2 requires signed frequency projection".into(),
                ));
            }
            Ok(sample)
        })();
        self.restore(&image)?;
        sample
    }

    pub(crate) fn transient_origin(&self) -> Option<f64> {
        match &self.transient {
            Transient::Osdi05(runtime) => runtime.origin,
            _ => None,
        }
    }

    /// Set the last accepted time for subsequent transient evaluations.
    /// All evaluation paths use the same origin until it is changed. Pass
    /// None outside a time step (the default, dt = 0). Older ABIs ignore it.
    /// This solver context is independent of device snapshots.
    pub fn set_transient_origin(&mut self, origin: Option<f64>) -> Result<()> {
        if let Transient::Osdi05(runtime) = &mut self.transient {
            if origin.is_some_and(|t| !t.is_finite() || t < 0.) {
                return Err(invalid("invalid transient origin"));
            }
            runtime.origin = origin;
        }
        Ok(())
    }

    /// Commit the successful, unlimited transient evaluation at this endpoint
    /// once. Restore the endpoint snapshot first if other probes intervened.
    /// Also commits host-managed event and delay histories.
    pub fn accept_step(&mut self, time: f64) -> Result<()> {
        let accept = self.model().accept;
        if accept.is_none() && !self.has_events() {
            return Ok(());
        };
        let Transient::Osdi05(runtime) = &mut self.transient else {
            unreachable!()
        };
        let step = runtime
            .pending
            .filter(|step| step.time == time)
            .ok_or_else(|| invalid("no matching transient evaluation to accept"))?;
        self.last_issued_epoch = self
            .last_issued_epoch
            .checked_add(1)
            .ok_or_else(|| invalid("arena epoch exhausted"))?;
        self.epoch = self.last_issued_epoch;
        runtime.pending = None;
        let Some(accept) = accept else {
            return self.commit_events(step);
        };
        let (inst, model) = self.data();
        let tolerances = self.configured_model.tolerances;
        // SAFETY: the checked descriptor stride selects the callback ABI.
        // The successful evaluation and its two state buffers are still
        // live (or restored from the same image), with exclusive access.
        unsafe {
            match accept {
                Accept::Basic(call) => call(inst, model),
                Accept::WithInfo(call) => {
                    HostSimParamTable::with_paras(step.gmin, self.tnom, tolerances, |paras| {
                        let states = self.model().layout.state;
                        let mut info = OsdiSimInfo05 {
                            base: OsdiSimInfo {
                                paras: *paras,
                                abstime: time,
                                prev_solve: self.storage.buffer_ptr(self.prev_solve()),
                                prev_state: self.storage.buffer_ptr(states[!self.current as usize]),
                                next_state: self.storage.buffer_ptr(states[self.current as usize]),
                                flags: step.flags,
                            },
                            dt: step.dt,
                        };
                        call(inst, model, (&raw mut info).cast());
                    })
                }
            }
        }
        self.commit_events(step)
    }

    /// Evaluate a compact voltage vector, advancing limiter state on success.
    /// Restore the accepted snapshot before retrying a rejected trial or a native
    /// evaluation error. Each Jacobian load has unit weight.
    pub fn eval(&mut self, v: &[f64], abstime: f64, flags: u32) -> Result<InstanceEvalOutput<'_>> {
        self.eval_with_gmin(v, abstime, flags, self.gmin)
    }

    pub fn eval_with_gmin(
        &mut self,
        v: &[f64],
        abstime: f64,
        flags: u32,
        gmin: f64,
    ) -> Result<InstanceEvalOutput<'_>> {
        self.eval_mode(v, abstime, flags, gmin, EvalMode::Full)
    }

    /// Evaluate residuals, limiter RHS (when enabled), and both Jacobians.
    /// Operating-point variables are not requested.
    pub fn eval_newton_with_gmin(
        &mut self,
        v: &[f64],
        abstime: f64,
        flags: u32,
        gmin: f64,
    ) -> Result<InstanceEvalOutput<'_>> {
        self.eval_mode(v, abstime, flags, gmin, EvalMode::Newton)
    }

    /// Evaluate the static operating-point or dynamic DAE equations as requested
    /// by the solver. Residual-only calls skip both Jacobian loaders.
    /// Transient calls also omit native derivative requests when the
    /// equations are independent of those flags.
    pub fn eval_dae_with_gmin(
        &mut self,
        v: &[f64],
        abstime: f64,
        flags: u32,
        gmin: f64,
        load_jacobians: bool,
    ) -> Result<InstanceEvalOutput<'_>> {
        let mode = self.dae_mode(flags, load_jacobians);
        self.eval_mode(v, abstime, flags, gmin, mode)
    }

    /// Largest absolute resistive current on a non-ground terminal of this
    /// instance. Read immediately after a successful unlimited DAE evaluation,
    /// before another evaluation or restore can replace the local stamp.
    pub fn last_terminal_current_scale(&self) -> f64 {
        let f = self.storage.values(self.model().layout.residual[0]);
        self.scatter
            .terminal_columns
            .iter()
            .map(|&slot| f[slot as usize].abs())
            .fold(0., f64::max)
    }

    /// Return the latest Berkeley bypass lane flags, including
    /// [RET_ANCHOR_HIT], [RET_UNCHANGED_JAC] and [RET_DORMANT_EXACT].
    /// Other evaluations return zero.
    pub fn last_eval_bits(&self) -> u32 {
        match &self.transient {
            Transient::BerkeleyBatch { bits, .. } => *bits,
            _ => 0,
        }
    }

    /// Whether the last evaluation loaded the unchanged Berkeley tangent.
    /// A residual-only call or a restore clears this indication.
    pub fn last_jacobian_unchanged(&self) -> bool {
        self.last_eval_bits() & RET_UNCHANGED_JAC != 0
    }

    /// Arena-local Jacobian generation. Compare only successful Newton
    /// publications from this device. A matching generation permits reusing
    /// factors with the same external RC matrix and integration coefficient.
    /// Residuals, charge history and limiter corrections remain independent.
    /// Legacy adapters conservatively advance on every Jacobian load.
    pub fn stamp_gen(&self) -> u64 {
        match &self.transient {
            Transient::BerkeleyBatch { history, .. } => history.stamp_gen,
            _ => self.last_issued_epoch,
        }
    }

    /// Drain Taylor, cutoff and table counts, including speculative calls.
    /// Full 16-lane jobs store their totals on the first arena. Drain all
    /// arenas in the job to include partial runs and earlier evaluations.
    pub fn take_bsim4_hits(&mut self) -> [u64; 3] {
        match &mut self.transient {
            Transient::BerkeleyBatch { history, .. } => std::mem::take(&mut history.hits),
            _ => [0; 3],
        }
    }

    /// Evaluate a DAE stamp directly from the solver vector. The binding
    /// lists one global index per active local node, in compact node order.
    pub fn eval_dae_mapped(
        &mut self,
        x: &[f64],
        rows: &[usize],
        time: f64,
        flags: u32,
        bias: impl Into<EvalBias>,
        load_jacobians: bool,
    ) -> Result<InstanceEvalOutput<'_>> {
        // Small, uncolored solver layouts have usize rows. Dispatch a
        // single Berkeley lane under the same policy as colored layouts.
        let preset = flags & (EVAL_BYPASS_AX | EVAL_BYPASS_MX);
        if (preset != 0 || (!load_jacobians && self.config.fast_residual))
            && self.is_berkeley_bsim4()
            && rows.len() <= 11
        {
            let mut compact = [0; 11];
            for (dest, &row) in compact.iter_mut().zip(rows) {
                *dest = u32::try_from(row).map_err(|_| invalid("invalid voltage binding"))?;
            }
            let stamp = if load_jacobians {
                MappedStamp::Newton
            } else {
                MappedStamp::Residual
            };
            return self.eval_single_lane(x, &compact[..rows.len()], time, flags, bias, stamp);
        }
        self.gather(x, rows, |i| i)?;
        self.eval_prepared(
            time,
            flags & !preset,
            bias,
            self.dae_mode(flags, load_jacobians),
        )
    }

    fn eval_single_lane(
        &mut self,
        x: &[f64],
        rows: &[u32],
        time: f64,
        flags: u32,
        bias: impl Into<EvalBias>,
        stamp: impl Into<BatchStamp>,
    ) -> Result<InstanceEvalOutput<'_>> {
        let mut output = None;
        Self::eval_mapped_batch(
            std::slice::from_mut(self),
            x,
            std::iter::once(rows),
            time,
            flags,
            bias,
            stamp,
            |out| output = Some(out),
        )?;
        Ok(output.unwrap())
    }

    /// Gather a batch plan's global rows directly into the native input buffer.
    /// Rows must be in active local order, with ground already removed.
    pub fn eval_mapped_stamp(
        &mut self,
        x: &[f64],
        rows: &[u32],
        time: f64,
        flags: u32,
        bias: impl Into<EvalBias>,
        stamp: impl Into<BatchStamp>,
    ) -> Result<InstanceEvalOutput<'_>> {
        let (stamp, fast) = stamp.into();
        let flags = flags & !(EVAL_BYPASS_AX | EVAL_BYPASS_MX);
        if matches!(stamp, MappedStamp::Residual) && (self.config.fast_residual || fast) {
            return self.eval_single_lane(x, rows, time, flags, bias, (stamp, fast));
        }
        self.eval_scalar_stamp(x, rows, time, flags, bias.into(), stamp)
    }

    // Final fallback for lanes that cannot enter V1, including a failed
    // eligibility check on a singleton. Never re-enter batch selection.
    fn eval_scalar_stamp(
        &mut self,
        x: &[f64],
        rows: &[u32],
        time: f64,
        flags: u32,
        bias: EvalBias,
        stamp: MappedStamp,
    ) -> Result<InstanceEvalOutput<'_>> {
        self.gather(x, rows, |i| i as usize)?;
        match stamp {
            MappedStamp::Transient(k) => self.eval_transient_prepared(time, flags, bias.gmin, k),
            _ => {
                let mode = self.dae_mode(flags, matches!(stamp, MappedStamp::Newton));
                self.eval_prepared(time, flags, bias, mode)
            }
        }
    }

    // Limit temporary lane storage independently of the solver's reduction tree.
    const BATCH_WIDTH: usize = 16;

    fn replayable_finger(&self) -> bool {
        // Private nodes can have different circuit indices. same_finger
        // compares every gathered voltage in compact descriptor order.
        self.report
            .as_ref()
            .is_some_and(|report| report.periodic_memoryless() && report.limiter_replays)
    }

    // One V1 call fixes the descriptor, evaluation flags, time, gmin,
    // nominal temperature and tolerances. The card also fixes setup gmin.
    fn same_finger(&self, other: &Self, anchor: Buffer) -> bool {
        Arc::ptr_eq(&self.configured_model, &other.configured_model)
            && self.replayable_finger()
            && other.replayable_finger()
            && self.active_nodes == other.active_nodes
            && same_state(
                &self.storage.values(self.input())[..self.active_nodes()],
                &other.storage.values(other.input())[..other.active_nodes()],
            )
            && same_state(self.state_values(), other.state_values())
            && self.same_instance_setup(other)
            && (anchor.len == 0
                || same_state(self.storage.values(anchor), other.storage.values(anchor)))
    }

    // The source has already committed its next state. Keep this finger's
    // own solve, scatter, native pointers and snapshot identity.
    fn replay_finger(&mut self, source: &Self, mode: EvalMode, anchor: Buffer, keep: bool) {
        // A later worker split can execute this follower independently.
        if !keep && anchor.len != 0 {
            self.buffer_mut(anchor)
                .copy_from_slice(source.storage.values(anchor));
        }
        if !keep {
            self.transient.forget_stamp();
        }
        self.restore_state_buffer(!self.current, source.state_values());
        let stamp = self.stamp_buffer(if keep { EvalMode::Residuals } else { mode });
        self.buffer_mut(stamp)
            .copy_from_slice(source.storage.values(stamp));
    }

    fn prepare_lane(&mut self, mode: EvalMode, overwrite: bool) -> BatchLane {
        let (inst, model) = self.data();
        let (solve, prev, next) = self.prepare_buffers(overwrite);
        let resident = overwrite && self.transient.resident() != 0;
        if !overwrite {
            self.clear_stamp(mode);
        }
        let l = &self.model().layout;
        BatchLane {
            inst,
            model,
            solve,
            prev,
            next,
            f: self.storage.buffer_ptr(l.residual[0]),
            q: self.storage.buffer_ptr(l.residual[1]),
            lr: self.storage.buffer_ptr(l.lim[0]),
            lq: self.storage.buffer_ptr(l.lim[1]),
            ret: EVAL_RET_FLAG_FATAL | if resident { RET_JAC_RESIDENT } else { 0 },
        }
    }

    /// Evaluate compact row bindings in instance order, splitting runs at
    /// configuration boundaries. Only the stateless 12-state Berkeley BSIM4
    /// adapter batches by default. [MappedStamp::FastResidual] also requests
    /// direct SKY130 currents for this call.
    #[allow(clippy::too_many_arguments)]
    pub fn eval_mapped_batch<'a, 'r>(
        arenas: &'a mut [Self],
        x: &[f64],
        bindings: impl ExactSizeIterator<Item = &'r [u32]>,
        time: f64,
        flags: u32,
        bias: impl Into<EvalBias>,
        stamp: impl Into<BatchStamp>,
        emit: impl FnMut(InstanceEvalOutput<'a>),
    ) -> Result<()> {
        Self::eval_batch_slice(arenas, x, bindings, time, flags, bias, stamp, None, emit)
    }

    /// Drain a selection in ascending device order for eval_mapped_batch_indexed.
    /// Only set bits access the arena table. A caller can dispatch several
    /// disjoint flag groups without scanning holes or renumbering bindings.
    pub fn packed_lanes<'a>(
        arenas: &mut [Option<&'a mut Self>],
        mut mask: u32,
    ) -> impl Iterator<Item = (usize, &'a mut Self)> {
        std::iter::from_fn(move || {
            if mask == 0 {
                return None;
            }
            let i = mask.trailing_zeros() as usize;
            mask &= mask - 1;
            Some((i, arenas[i].take().expect("missing active OSDI lane")))
        })
    }

    /// Evaluate selected, disjoint arenas in iterator order. The original
    /// index selects the voltage binding and identifies the emitted stamp.
    /// Compatible entries share a native batch even across gaps in indices.
    #[allow(clippy::too_many_arguments)]
    pub fn eval_mapped_batch_indexed<'a, 'r>(
        arenas: impl Iterator<Item = (usize, &'a mut Self)>,
        x: &[f64],
        bindings: impl Fn(usize) -> &'r [u32],
        time: f64,
        flags: u32,
        bias: impl Into<EvalBias>,
        stamp: impl Into<BatchStamp>,
        emit: impl FnMut(usize, InstanceEvalOutput<'a>),
    ) -> Result<()> {
        Self::eval_batch_impl(
            arenas,
            x,
            |i| Ok(bindings(i)),
            time,
            flags,
            bias,
            stamp,
            None,
            emit,
        )
    }

    /// Like [Self::eval_mapped_batch_indexed], with [Self::last_eval_bits]
    /// alongside each borrowed stamp. Scalar and non-bypass calls emit zero.
    #[allow(clippy::too_many_arguments)]
    pub fn eval_batch_with_bits<'a, 'r>(
        arenas: impl Iterator<Item = (usize, &'a mut Self)>,
        x: &[f64],
        bindings: impl Fn(usize) -> &'r [u32],
        time: f64,
        flags: u32,
        bias: impl Into<EvalBias>,
        stamp: impl Into<BatchStamp>,
        emit: impl FnMut(usize, InstanceEvalOutput<'a>, u32),
    ) -> Result<()> {
        Self::eval_batch_bits_impl(
            arenas,
            x,
            |i| Ok(bindings(i)),
            time,
            flags,
            bias,
            stamp,
            None,
            emit,
        )
    }

    /// Like [Self::eval_batch_with_bits], also supplying the device-local
    /// [Self::stamp_gen] while the result is borrowed. Only certified
    /// Newton matrices have a key. On `None` discard any cached factor.
    #[allow(clippy::too_many_arguments)]
    pub fn eval_batch_with_stamp_gen<'a, 'r>(
        arenas: impl Iterator<Item = (usize, &'a mut Self)>,
        x: &[f64],
        bindings: impl Fn(usize) -> &'r [u32],
        time: f64,
        flags: u32,
        bias: impl Into<EvalBias>,
        stamp: impl Into<BatchStamp>,
        emit: impl FnMut(usize, InstanceEvalOutput<'a>, u32, Option<u64>),
    ) -> Result<()> {
        Self::eval_batch_inner(
            arenas,
            x,
            |i| Ok(bindings(i)),
            time,
            flags,
            bias,
            stamp,
            None,
            emit,
        )
    }

    /// Sets the grouping policy for this call. When `native` is true,
    /// adjacent compatible instances share one native call if the descriptor
    /// and V1 callback belong to the same loaded image. Otherwise use scalar
    /// evaluation, including transient chords and accept hooks. On failure only
    /// successful predecessors are emitted, and the failing callback gets an epoch.
    #[allow(clippy::too_many_arguments)]
    pub fn eval_mapped_batch_with_native<'a, 'r>(
        arenas: &'a mut [Self],
        x: &[f64],
        bindings: impl ExactSizeIterator<Item = &'r [u32]>,
        time: f64,
        flags: u32,
        bias: impl Into<EvalBias>,
        stamp: impl Into<BatchStamp>,
        native: bool,
        emit: impl FnMut(InstanceEvalOutput<'a>),
    ) -> Result<()> {
        let policy = if native {
            BatchPolicy::Native
        } else {
            BatchPolicy::Scalar
        };
        let (stamp, fast) = stamp.into();
        Self::eval_batch_slice(
            arenas,
            x,
            bindings,
            time,
            flags,
            bias,
            (stamp, fast),
            policy,
            emit,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn eval_batch_slice<'a, 'r>(
        arenas: &'a mut [Self],
        x: &[f64],
        mut bindings: impl ExactSizeIterator<Item = &'r [u32]>,
        time: f64,
        flags: u32,
        bias: impl Into<EvalBias>,
        stamp: impl Into<BatchStamp>,
        policy: impl Into<Option<BatchPolicy>>,
        mut emit: impl FnMut(InstanceEvalOutput<'a>),
    ) -> Result<()> {
        let wrong_count = || OsdiError::LayoutMismatch("wrong batch binding count".into());
        if bindings.len() != arenas.len() {
            return Err(wrong_count());
        }
        // ExactSizeIterator is a safe trait. Treat premature exhaustion
        // like any other invalid binding, including prefix error ordering.
        Self::eval_batch_impl(
            arenas.iter_mut().enumerate(),
            x,
            |_| bindings.next().ok_or_else(wrong_count),
            time,
            flags,
            bias,
            stamp,
            policy,
            |_, out| emit(out),
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn eval_batch_impl<'a, 'r>(
        arenas: impl Iterator<Item = (usize, &'a mut Self)>,
        x: &[f64],
        rows: impl FnMut(usize) -> Result<&'r [u32]>,
        time: f64,
        flags: u32,
        bias: impl Into<EvalBias>,
        stamp: impl Into<BatchStamp>,
        policy: impl Into<Option<BatchPolicy>>,
        mut emit: impl FnMut(usize, InstanceEvalOutput<'a>),
    ) -> Result<()> {
        Self::eval_batch_bits_impl(
            arenas,
            x,
            rows,
            time,
            flags,
            bias,
            stamp,
            policy,
            |i, out, _| emit(i, out),
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn eval_batch_bits_impl<'a, 'r>(
        arenas: impl Iterator<Item = (usize, &'a mut Self)>,
        x: &[f64],
        rows: impl FnMut(usize) -> Result<&'r [u32]>,
        time: f64,
        flags: u32,
        bias: impl Into<EvalBias>,
        stamp: impl Into<BatchStamp>,
        policy: impl Into<Option<BatchPolicy>>,
        mut emit: impl FnMut(usize, InstanceEvalOutput<'a>, u32),
    ) -> Result<()> {
        Self::eval_batch_inner(
            arenas,
            x,
            rows,
            time,
            flags,
            bias,
            stamp,
            policy,
            |i, out, bits, _| emit(i, out, bits),
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn eval_batch_inner<'a, 'r>(
        arenas: impl Iterator<Item = (usize, &'a mut Self)>,
        x: &[f64],
        mut rows: impl FnMut(usize) -> Result<&'r [u32]>,
        time: f64,
        flags: u32,
        bias: impl Into<EvalBias>,
        stamp: impl Into<BatchStamp>,
        policy: impl Into<Option<BatchPolicy>>,
        mut emit: impl FnMut(usize, InstanceEvalOutput<'a>, u32, Option<u64>),
    ) -> Result<()> {
        let bias = bias.into();
        let policy = policy.into();
        let (stamp, request_fast) = stamp.into();
        let preset = flags & (EVAL_BYPASS_AX | EVAL_BYPASS_MX);
        let flags = flags & !(preset | EVAL_OVERWRITE);
        // Only the written prefix is passed to V1. Keep it across chunks
        // and leave the whole native workspace cold on an all-hit call.
        #[derive(Default)]
        struct NativeBatch {
            lanes: [BatchLane; OsdiArena::BATCH_WIDTH],
            hot_entries: [*mut MxHot; OsdiArena::BATCH_WIDTH],
            leaders: [usize; OsdiArena::BATCH_WIDTH],
            finger_keys: [u32; OsdiArena::BATCH_WIDTH],
        }
        enum Work {
            Native(usize),
            Hit(mx_hot::Prediction),
            Done(u32),
        }
        let mut native = None;
        let mut run: [Option<(usize, &mut Self, Work)>; Self::BATCH_WIDTH] =
            [const { None }; Self::BATCH_WIDTH];
        let mut arenas = arenas.peekable();
        while let Some((first_index, first)) = arenas.peek() {
            // Check each run independently, including mixed libraries and indexed gaps.
            let config = first.config;
            let batch_policy = policy.unwrap_or(config.batch);
            let scalar = batch_policy == BatchPolicy::Scalar;
            let fast_residual =
                (config.fast_residual || request_fast) && matches!(stamp, MappedStamp::Residual);
            // Direct currents are available only through V1. Scalar fast
            // residuals use the same callback with a single lane.
            let berkeley =
                first.num_states() == 12 && first.stateless_instance() && first.is_berkeley_bsim4();
            let ordinary = berkeley && flags & (CALC_OP | CALC_NOISE | ANALYSIS_NOISE) == 0;
            let taylor = ordinary && matches!(preset, EVAL_BYPASS_AX | EVAL_BYPASS_MX);
            let Some(eval) = first.lib.eval_batch.filter(|_| {
                (berkeley && (!scalar || fast_residual || taylor))
                    || batch_policy == BatchPolicy::Native
            }) else {
                let (i, a) = arenas.next().unwrap();
                emit(
                    i,
                    a.eval_scalar_stamp(x, rows(i)?, time, flags, bias, stamp)?,
                    0,
                    None,
                );
                continue;
            };
            let mode = match stamp {
                MappedStamp::Transient(_) => EvalMode::Newton,
                _ => first.dae_mode(flags, matches!(stamp, MappedStamp::Newton)),
            };
            let library = Arc::as_ptr(&first.lib);
            let tnom = first.tnom;
            let tolerances = first.configured_model.tolerances;
            // Only opt in for plain transient loads. Exclude initialization,
            // mixed analyses and any caller-supplied private flags.
            const ORDINARY_TRAN: u32 = ANALYSIS_TRAN
                | ENABLE_LIM
                | CALC_RESIST_RESIDUAL
                | CALC_REACT_RESIDUAL
                | CALC_RESIST_JACOBIAN
                | CALC_REACT_JACOBIAN
                | CALC_RESIST_LIM_RHS
                | CALC_REACT_LIM_RHS;
            let overwrite = taylor
                && first.lib.bsim4_overwrite
                && (preset == EVAL_BYPASS_MX || first.lib.ax_resident)
                && flags & ANALYSIS_TRAN != 0
                && flags & !ORDINARY_TRAN == 0
                && matches!(mode, EvalMode::Newton | EvalMode::Residuals);
            let mx = overwrite && preset == EVAL_BYPASS_MX && first.lib.mx_hot;
            let reuse = taylor && first.transient.can_reuse();
            // Older adapters keep their anchors private. Only deduplicate
            // Taylor lanes when we can also replay their native reference.
            let anchor = Buffer {
                off: first.lib.bypass_offset,
                len: if taylor { first.lib.bypass_words } else { 0 },
            };
            let replay = ordinary && preset != EVAL_BYPASS_MX && (!taylor || anchor.len != 0);
            let compare = Buffer {
                off: anchor.off,
                len: if reuse { anchor.len } else { 0 },
            };
            // Indexed calls may skip devices or start partway through a chunk.
            let chunk = first_index / Self::BATCH_WIDTH;
            let mut prepared = 0;
            let mut distinct = 0;
            let mut status = Ok(());
            // Bound the original run before removing duplicates. A replay
            // never makes room for a finger from the following chunk.
            let width = if scalar { 1 } else { Self::BATCH_WIDTH };
            while prepared < width {
                let Some((i, a)) = arenas.next_if(|(i, a)| {
                    a.config == config
                        && (!replay || i / Self::BATCH_WIDTH == chunk)
                        && (!taylor || a.transient.can_reuse() == reuse)
                        && Arc::as_ptr(&a.lib) == library
                        && a.tnom.to_bits() == tnom.to_bits()
                        && a.configured_model.tolerances == tolerances
                        && a.psp_stamp == PspStamp::Ordinary
                        && !a.combined
                        && a.junctions.is_none()
                        && a.last_issued_epoch != u64::MAX
                }) else {
                    break;
                };
                status = rows(i).and_then(|rows| a.gather(x, rows, |i| i as usize));
                // Run the valid prefix before reporting a later binding error.
                if status.is_err() {
                    break;
                }
                let pos = prepared;
                prepared += 1;
                if overwrite {
                    a.clear_input_suffix();
                    if let Transient::BerkeleyBatch { history, .. } = a.berkeley() {
                        history.select(preset, stamp);
                    }
                }
                let mut hint = 0;
                if mx && reuse {
                    match a.mx_predict(mode, flags, bias.gmin, distinct != 0) {
                        Ok(hit) => {
                            run[pos] = Some((i, a, Work::Hit(hit)));
                            continue;
                        }
                        Err(miss) => hint = miss,
                    }
                }
                let batch = native.get_or_insert_with(NativeBatch::default);
                if replay {
                    // Distinct nets often have identical voltages at DC startup
                    // or on a settled rail. Filter by wiring first. Collisions
                    // still require every bitwise check in same_finger.
                    let key = a.scatter.terminal_key;
                    if let Some(lane) = batch.finger_keys[..distinct]
                        .iter()
                        .zip(&batch.leaders)
                        .position(|(&k, &j)| {
                            k == key && a.same_finger(run[j].as_ref().unwrap().1, compare)
                        })
                    {
                        if !overwrite {
                            a.clear_input_suffix();
                        }
                        run[pos] = Some((i, a, Work::Native(lane)));
                        continue;
                    }
                    batch.finger_keys[distinct] = key;
                }
                let mut lane = a.prepare_lane(mode, overwrite);
                if mx {
                    let Transient::BerkeleyBatch { hot, .. } = a.berkeley() else {
                        unreachable!()
                    };
                    batch.hot_entries[distinct] =
                        ptr::from_mut(&mut hot.get_or_insert_with(Box::default).anchor);
                    lane.ret |= hint;
                }
                batch.lanes[distinct] = lane;
                batch.leaders[distinct] = pos;
                run[pos] = Some((i, a, Work::Native(distinct)));
                distinct += 1;
            }
            if prepared == 0 {
                status?;
                let (i, a) = arenas.next().unwrap();
                emit(
                    i,
                    a.eval_scalar_stamp(x, rows(i)?, time, flags, bias, stamp)?,
                    0,
                    None,
                );
                continue;
            }
            if distinct != 0 {
                let batch = native.as_mut().unwrap();
                // Private Berkeley V1 bit. DynamicResiduals still requests a
                // Jacobian even though it skips the additive load.
                let mut native_flags = mode.native_flags(flags);
                if ordinary && mode == EvalMode::Residuals && (fast_residual || taylor) {
                    native_flags |= EVAL_FAST_RESIDUAL;
                }
                if overwrite {
                    native_flags |= EVAL_OVERWRITE;
                }
                if taylor {
                    native_flags |= preset | EVAL_REPORT_HITS;
                    if !reuse {
                        native_flags |= EVAL_RESET_BYPASS;
                    }
                }
                HostSimParamTable::with_paras(bias, tnom, tolerances, |paras| {
                    let mut extended;
                    let parameters = if mx {
                        native_flags |= EVAL_MX_HOT;
                        extended = MxParas {
                            base: *paras,
                            entries: batch.hot_entries.as_ptr(),
                        };
                        ptr::from_mut(&mut extended).cast()
                    } else {
                        ptr::from_mut(paras)
                    };
                    // SAFETY: The checked batch callback receives distinct lanes with disjoint
                    // storage and live parameter and optional hot-entry tables.
                    unsafe {
                        eval(
                            batch.lanes.as_mut_ptr(),
                            distinct as u32,
                            parameters,
                            time,
                            native_flags,
                            u32::from(!mode.residual_only()),
                        )
                    }
                });
            }
            // Commit the executed prefix before handing borrows to caller
            // code. Later scratch was staged but never swapped.
            let mut completed = 0;
            let mut job_hits = [0; 3];
            for pos in 0..prepared {
                let (prefix, tail) = run.split_at_mut(pos);
                let (_, a, work) = tail[0].as_mut().unwrap();
                // Staging excluded exhausted epochs, including on a failed lane.
                a.last_issued_epoch += 1;
                a.epoch = a.last_issued_epoch;
                let lane = match *work {
                    Work::Hit(hit) => {
                        let counts = (prepared == Self::BATCH_WIDTH).then_some(&mut job_hits);
                        *work = Work::Done(a.mx_publish(mode, flags, hit, counts));
                        completed += 1;
                        continue;
                    }
                    Work::Native(lane) => lane,
                    Work::Done(_) => unreachable!(),
                };
                let batch = native.as_ref().unwrap();
                let leader = batch.leaders[lane];
                let ret = batch.lanes[lane].ret;
                // Preserve the public V1 hit bits. AX residency is a private
                // handshake between the arena and the negotiated callback.
                let bits = if preset == EVAL_BYPASS_AX && overwrite {
                    ret & !(RET_AX_KEPT | RET_JAC_RESIDENT)
                } else {
                    ret
                };
                *work = Work::Done(bits);
                if let Err(e) = Self::check_return(ret) {
                    a.reset_bypass();
                    status = Err(e);
                    break;
                }
                if mx {
                    a.mx_record_native(mode, flags, bias.gmin, ret);
                }
                let resident = overwrite && a.transient.resident() == preset;
                let keep = resident
                    && if leader < pos && mode.residual_only() {
                        ret & RET_JAC_RESIDENT != 0
                    } else if leader < pos || preset == EVAL_BYPASS_MX {
                        ret & RET_UNCHANGED_JAC != 0
                    } else {
                        ret & RET_AX_KEPT != 0
                    };
                if leader < pos {
                    a.replay_finger(prefix[leader].as_ref().unwrap().1, mode, anchor, keep);
                }
                a.commit_buffers();
                if taylor {
                    let Transient::BerkeleyBatch {
                        reset_bypass,
                        history,
                        bits: last_bits,
                        hot,
                        ..
                    } = a.berkeley()
                    else {
                        unreachable!()
                    };
                    // AX, mixed analyses and non-overwrite calls can replace
                    // the native anchor without publishing a mirror.
                    if !mx && let Some(h) = hot {
                        h.invalidate_anchor();
                    }
                    *reset_bypass = false;
                    // C checks the reference gmin bitwise and confirms residency
                    // only after a full publication or a compatible hit.
                    let certified = overwrite && ret & RET_JAC_RESIDENT != 0;
                    if mode.residual_only() {
                        // A leader's residual cannot certify a follower's slots.
                        if !certified && history.resident != 0 {
                            history.invalidate();
                        }
                    } else {
                        if !keep {
                            history.invalidate();
                        }
                        if certified {
                            history.resident = preset;
                        }
                    }
                    *last_bits = bits;
                    // Partial runs can be drained individually by their callers.
                    let counts = if prepared == Self::BATCH_WIDTH {
                        &mut job_hits
                    } else {
                        &mut history.hits
                    };
                    counts[0] += u64::from(ret & RET_TAYLOR != 0);
                    counts[1] += u64::from(ret & RET_CUTOFF != 0);
                    // Replay reuses a stamp without evaluating the table.
                    counts[2] += u64::from(leader == pos && ret & RET_TABLE != 0);
                } else {
                    a.transient.forget_stamp();
                }
                completed += 1;
            }
            if taylor && prepared == Self::BATCH_WIDTH && completed != 0 {
                let first = &mut run[0].as_mut().unwrap().1;
                if let Transient::BerkeleyBatch { history, .. } = &mut first.transient {
                    for (count, delta) in history.hits.iter_mut().zip(job_hits) {
                        *count += delta;
                    }
                }
            }
            for slot in &mut run[..completed] {
                let Some((i, a, Work::Done(ret))) = slot.take() else {
                    unreachable!()
                };
                // V1 excludes descriptors with a bound_step slot.
                emit(
                    i,
                    a.stamp_output(mode, ret, None, overwrite),
                    if taylor { ret } else { 0 },
                    (!mode.residual_only() && a.transient.resident() != 0).then(|| a.stamp_gen()),
                );
            }
            status?;
        }
        Ok(())
    }

    fn gather<T: Copy>(&mut self, x: &[f64], rows: &[T], index: impl Fn(T) -> usize) -> Result<()> {
        if rows.len() != self.active_nodes() {
            return Err(OsdiError::LayoutMismatch(
                "wrong voltage binding size".into(),
            ));
        }
        // The next solve is disjoint from the committed replay key.
        let solve = &mut self.storage.values_mut(self.input())[..rows.len()];
        for (dst, &i) in solve.iter_mut().zip(rows) {
            *dst = *x
                .get(index(i))
                .ok_or_else(|| invalid("invalid voltage binding"))?;
        }
        Ok(())
    }

    /// Transient Newton stamp. For the pinned additive PSP103 loaders,
    /// return JR + k*JQ in jr and an empty jq. Other models return both.
    pub fn eval_transient_stamp(
        &mut self,
        v: &[f64],
        time: f64,
        flags: u32,
        gmin: f64,
        k: f64,
    ) -> Result<InstanceEvalOutput<'_>> {
        if flags & (EVAL_BYPASS_AX | EVAL_BYPASS_MX) != 0
            && self.is_berkeley_bsim4()
            && v.len() <= 11
        {
            let rows = std::array::from_fn::<_, 11, _>(|i| i as u32);
            let stamp = if flags & ANALYSIS_STATIC != 0 {
                MappedStamp::Newton
            } else {
                MappedStamp::Transient(k)
            };
            return self.eval_single_lane(v, &rows[..v.len()], time, flags, gmin, stamp);
        }
        self.prepare_local(v)?;
        self.eval_transient_prepared(time, flags & !(EVAL_BYPASS_AX | EVAL_BYPASS_MX), gmin, k)
    }

    fn eval_transient_prepared(
        &mut self,
        time: f64,
        flags: u32,
        gmin: f64,
        k: f64,
    ) -> Result<InstanceEvalOutput<'_>> {
        // A local chord is valid only inside this Newton stage. The solver
        // always checks the true unlimited residual before accepting a step.
        if matches!(self.transient, Transient::Chord(t, g, scale) if (t, g, scale) == (time, gmin, k))
            && flags == ANALYSIS_TRAN | ENABLE_LIM
        {
            let l = &self.model().layout;
            let v = &self.storage.values(self.input())[..self.active_nodes()];
            let old = self.storage.values(self.prev_solve());
            if v.iter().zip(old).all(|(a, b)| (a - b).abs() <= 1e-9) {
                let jr = self.storage.values(l.jac[0]);
                // Equivalent limiter correction J*(v_anchor - v), including kQ.
                // SAFETY: The layout reserves an aligned limiter entry per node, covering
                // all active rows and disjoint from the voltage, history and stamp slices.
                let rhs = unsafe {
                    std::slice::from_raw_parts_mut(self.storage.buffer_ptr(l.lim[0]), v.len())
                };
                rhs.fill(0.);
                for (&(r, c), &g) in self.scatter.jacobian.iter().zip(jr) {
                    if r != GROUND && c != GROUND {
                        rhs[r as usize] += g * (old[c as usize] - v[c as usize]);
                    }
                }
                return Ok(InstanceEvalOutput {
                    scatter: &self.scatter,
                    jr,
                    jq: &[],
                    limited: false,
                    bound_step: None,
                    f: &self.storage.values(l.residual[0])[..v.len()],
                    q: &self.storage.values(l.residual[1])[..v.len()],
                    lim_rhs_resist: rhs,
                    lim_rhs_react: &self.storage.values(l.lim[1])[..v.len()],
                });
            }
        }
        let mode = if self.psp_stamp == PspStamp::Combined {
            EvalMode::Combined(k)
        } else {
            EvalMode::Newton
        };
        self.eval_prepared(time, flags, gmin, mode)
    }

    fn dae_mode(&self, flags: u32, load_jacobians: bool) -> EvalMode {
        match (flags & ANALYSIS_STATIC != 0, load_jacobians) {
            (true, true) => EvalMode::StaticNewton,
            (false, true) => EvalMode::Newton,
            (true, false) => EvalMode::Residuals,
            (false, false)
                if flags & ANALYSIS_TRAN != 0
                    && (self.psp_stamp == PspStamp::Combined || self.lib.explicit_residuals) =>
            {
                EvalMode::Residuals
            }
            (false, false) => EvalMode::DynamicResiduals,
        }
    }

    /// Evaluate only the residuals and, when limiting is enabled, the limiter RHS.
    /// Returns empty `jr` and `jq` slices, as in [Self::eval_dae_with_gmin].
    pub fn eval_residuals_with_gmin(
        &mut self,
        v: &[f64],
        abstime: f64,
        flags: u32,
        gmin: f64,
    ) -> Result<InstanceEvalOutput<'_>> {
        self.eval_mode(v, abstime, flags, gmin, EvalMode::Residuals)
    }

    fn eval_mode(
        &mut self,
        v: &[f64],
        abstime: f64,
        flags: u32,
        gmin: f64,
        mode: EvalMode,
    ) -> Result<InstanceEvalOutput<'_>> {
        if mode == EvalMode::Residuals
            && self.config.fast_residual
            && self.is_berkeley_bsim4()
            && v.len() <= 11
        {
            let rows = std::array::from_fn::<_, 11, _>(|i| i as u32);
            return self.eval_single_lane(
                v,
                &rows[..v.len()],
                abstime,
                flags,
                gmin,
                MappedStamp::Residual,
            );
        }
        self.prepare_local(v)?;
        self.eval_prepared(abstime, flags, gmin, mode)
    }

    fn prepare_local(&mut self, v: &[f64]) -> Result<()> {
        let n = self.active_nodes();
        if v.len() != n {
            return Err(OsdiError::LayoutMismatch(format!(
                "expected {n} voltages, received {}",
                v.len()
            )));
        }
        self.storage.values_mut(self.input())[..n].copy_from_slice(v);
        Ok(())
    }

    fn issue_epoch(&mut self) -> Result<()> {
        // A failed callback can still modify a stateful instance. Its entry
        // snapshot must not be skipped when the caller rolls back.
        self.last_issued_epoch = self
            .last_issued_epoch
            .checked_add(1)
            .ok_or_else(|| invalid("arena epoch exhausted"))?;
        self.epoch = self.last_issued_epoch;
        Ok(())
    }

    fn check_return(flags: u32) -> Result<()> {
        if flags & (EVAL_RET_FLAG_FATAL | EVAL_RET_FLAG_FINISH | EVAL_RET_FLAG_STOP) != 0 {
            return Err(OsdiError::EvalFailed { flags });
        }
        Ok(())
    }

    fn clear_input_suffix(&mut self) {
        // Clear collapsed nodes and the ground sentinel, including on replay.
        let n = self.active_nodes();
        self.storage.values_mut(self.input())[n..].fill(0.);
    }

    fn prepare_buffers(&mut self, overwrite: bool) -> (*mut f64, *mut f64, *mut f64) {
        if !overwrite {
            self.clear_input_suffix();
        }
        let l = &self.lib.models[self.id as usize].layout;
        let current = self.current as usize;
        let next = (!self.current) as usize;
        if !overwrite && l.state[current].len != 0 {
            self.storage.copy(l.state[current], l.state[next]);
        }
        (
            self.storage.buffer_ptr(l.solve[next]),
            self.storage.buffer_ptr(l.state[current]),
            self.storage.buffer_ptr(l.state[next]),
        )
    }

    fn eval_prepared(
        &mut self,
        abstime: f64,
        flags: u32,
        bias: impl Into<EvalBias>,
        mode: EvalMode,
    ) -> Result<InstanceEvalOutput<'_>> {
        let bias = bias.into();
        let gmin = bias.gmin;
        let induced = (self.psp_stamp == PspStamp::Clocked
            && flags & ANALYSIS_TRAN != 0
            && mode != EvalMode::NoiseSources)
            .then(|| self.psp_noise_branch())
            .flatten()
            .map(|(noi, flow)| self.induced_transfer(noi, flow, abstime, flags, bias))
            .transpose()?;
        let (inst, model) = self.data();
        let mut dt = 0.;
        if let Transient::Osdi05(runtime) = &mut self.transient {
            runtime.pending = None;
            if flags & ANALYSIS_TRAN != 0
                && flags & (ANALYSIS_IC | FINAL_STEP) == 0
                && let Some(origin) = runtime.origin
            {
                // Historical charge probes at or before the origin are not steps.
                dt = (abstime - origin).max(0.);
            }
        } else if matches!(self.transient, Transient::Chord(..)) {
            self.transient = Transient::Idle;
        }
        self.transient.forget_stamp();
        self.issue_epoch()?;
        // OpenVAF omits pure small-signal columns from F and Q. In a
        // transient noise solve their unknowns carry real samples. Even a
        // residual-only verification needs the local G and C at this bias.
        let noise = flags & ANALYSIS_TRAN != 0
            && mode != EvalMode::NoiseSources
            && self.model().noise_nodes.iter().any(|&node| {
                let col = self.scatter.node_mapping[node] as usize;
                self.scatter.slot_class.get(col) == Some(&crate::SlotClass::SmallSignal)
                    && self.storage.values(self.input())[col] != 0.
            });
        let load = if (noise || induced.is_some()) && mode.residual_only() {
            EvalMode::Newton
        } else {
            mode
        };
        let flags = load.native_flags(flags);
        self.prepare_transitions(abstime);
        let (solve, prev_state, next_state) = self.prepare_buffers(false);
        let handle = self.callback_handle();
        let m = &self.lib.models[self.id as usize];
        let bound_step;
        let corner;
        let ret;
        // SAFETY: The live instance has exclusive solve and state buffers from prepare_buffers.
        // The extended record covers both ABI versions. The loader validated optional
        // discontinuity and bound offsets.
        unsafe {
            ret = HostSimParamTable::with_paras(
                bias,
                self.tnom,
                self.configured_model.tolerances,
                |paras| {
                    let mut info = OsdiSimInfo05 {
                        base: OsdiSimInfo {
                            paras: *paras,
                            abstime,
                            prev_solve: solve,
                            prev_state,
                            next_state,
                            flags,
                        },
                        dt,
                    };
                    (m.eval)(handle, inst, model, (&raw mut info).cast::<OsdiSimInfo>())
                },
            );
            crate::limiter::check_log(handle)?;
            Self::check_return(ret)?;
            corner = ret & RET_FLAG_STOP_STEP != 0
                || m.events
                    .discontinuity
                    .is_some_and(|off| self.storage.ptr::<i32>(off as usize).read() >= 0);
            bound_step = if m.bound != u32::MAX
                && (flags & ANALYSIS_TRAN != 0 || !matches!(self.transient, Transient::Osdi05(_)))
            {
                let dt = self.storage.ptr::<f64>(m.bound as usize).read();
                if dt.is_nan() || dt <= 0.0 {
                    return Err(invalid("nonpositive or NaN bound_step"));
                }
                dt.is_finite().then_some(dt)
            } else {
                None
            };
        }
        // Commit both buffers only after a successful callback. The junction
        // loader reads the newly committed voltage.
        self.commit_buffers();
        self.load_dae_stamp(abstime, flags, load)?;
        if noise {
            self.add_noise_residuals();
        }
        if let Some(transfer) = induced {
            self.stamp_induced_noise(transfer)?;
        }
        let events = self.has_events();
        if (self.has_accept() || events)
            && dt.is_finite()
            && (dt > 0.
                || (events
                    && flags & ANALYSIS_TRAN != 0
                    && flags & (ANALYSIS_IC | FINAL_STEP) != 0))
            && ret & EVAL_RET_FLAG_LIM == 0
            && let Transient::Osdi05(runtime) = &mut self.transient
        {
            runtime.pending = Some(StepInfo {
                corner,
                time: abstime,
                dt,
                flags,
                gmin,
            });
        }
        let m = &self.lib.models[self.id as usize];
        if let EvalMode::Combined(k) = mode
            && matches!(self.transient, Transient::Idle)
            && m.states == 0
            && flags == mode.native_flags(ANALYSIS_TRAN | ENABLE_LIM)
            && ret == 0
            && bound_step.is_none()
            && self
                .report
                .as_ref()
                .is_some_and(|r| r.purity == crate::Purity::Pure)
        {
            self.transient = Transient::Chord(abstime, gmin, k);
        }
        Ok(self.stamp_output(mode, ret, bound_step, false))
    }

    /// External rows of the private NOI voltage and NOII flow eligible
    /// for the unresolved-pole reduction in clocked transient noise.
    pub fn clocked_gate_pole(&self) -> Option<(usize, usize)> {
        if self.gate_step_exponent == 0 {
            return None;
        }
        let (noi, flow) = self.psp_noise_branch()?;
        let rows = &self.scatter.local_to_external;
        Some((rows[noi] as usize, rows[flow] as usize))
    }

    fn psp_noise_branch(&self) -> Option<(usize, usize)> {
        let (noi, flow) = self.model().psp_noise_branch?;
        let noi = self.scatter.node_mapping[noi] as usize;
        let flow = self.scatter.node_mapping[flow] as usize;
        (self.scatter.slot_class.get(noi) == Some(&crate::SlotClass::Internal)
            && self.scatter.slot_class.get(flow) == Some(&crate::SlotClass::Flow))
        .then_some((noi, flow))
    }

    fn noi_conductance(&self, noi: usize) -> Result<f64> {
        let g: f64 = self
            .scatter
            .jacobian
            .iter()
            .zip(self.storage.values(self.model().layout.jac[0]))
            .filter(|&(&(r, c), _)| r as usize == noi && c as usize == noi)
            .map(|(_, g)| *g)
            .sum();
        if g > 0. && g.is_finite() {
            Ok(g)
        } else {
            Err(OsdiError::NoiseDensity(format!(
                "invalid PSP103 NOI conductance {g}"
            )))
        }
    }

    // Include the internal equation and all its transfer paths, in
    // descriptor order. A slot tied to a large-signal node has already
    // been accounted for by the residual callback.
    fn add_noise_residuals(&mut self) {
        let layout = &self.lib.models[self.id as usize].layout;
        let solve = self.prev_solve();
        for (k, &(row, col)) in self.scatter.jacobian.iter().enumerate() {
            if row == GROUND
                || col == GROUND
                || self.scatter.slot_class[col as usize] != crate::SlotClass::SmallSignal
            {
                continue;
            }
            let value = self.storage.values(solve)[col as usize];
            for j in 0..2 {
                let contribution = self.storage.values(layout.jac[j])[k] * value;
                self.storage.values_mut(layout.residual[j])[row as usize] += contribution;
            }
        }
    }

    fn stamp_output(
        &self,
        mode: EvalMode,
        ret: u32,
        bound_step: Option<f64>,
        overwrite: bool,
    ) -> InstanceEvalOutput<'_> {
        let n = self.active_nodes();
        let l = &self.model().layout;
        let (jr, jq) = if mode.residual_only() {
            (&[][..], &[][..])
        } else if self.combined {
            (self.storage.values(l.jac[0]), &[][..])
        } else if mode == EvalMode::StaticNewton {
            let zero = l.static_jq.get_or_init(|| vec![0.; l.jac[1].len].into());
            (self.storage.values(l.jac[0]), &zero[..])
        } else {
            (self.storage.values(l.jac[0]), self.storage.values(l.jac[1]))
        };
        let limited = ret & EVAL_RET_FLAG_LIM != 0;
        let lim = |buffer| {
            if overwrite && !limited {
                // The negotiated descriptor has at most eleven compact rows.
                static ZERO: [f64; 11] = [0.0; 11];
                &ZERO[..n]
            } else {
                &self.storage.values(buffer)[..n]
            }
        };
        InstanceEvalOutput {
            scatter: &self.scatter,
            f: &self.storage.values(l.residual[0])[..n],
            q: &self.storage.values(l.residual[1])[..n],
            jr,
            jq,
            lim_rhs_resist: lim(l.lim[0]),
            lim_rhs_react: lim(l.lim[1]),
            limited,
            bound_step,
        }
    }

    fn stamp_buffer(&self, mode: EvalMode) -> StampBuffer {
        let l = &self.lib.models[self.id as usize].layout;
        // F through the last output form a contiguous, initialized prefix.
        // Static Newton invalidates residency in clear_stamp. The next
        // split load clears through JQ again, including on finger replay.
        let last = if mode.residual_only() {
            l.lim[1]
        } else if self.combined || mode == EvalMode::StaticNewton {
            l.jac[0]
        } else {
            l.jac[1]
        };
        StampBuffer {
            off: 0,
            len: last.off / size_of::<f64>() + last.len,
        }
    }

    fn clear_stamp(&mut self, mode: EvalMode) {
        // Additive lanes are staged before the call. An earlier lane can
        // fail, leaving this matrix cleared without a corresponding commit.
        if !mode.residual_only() || self.transient.resident() == EVAL_BYPASS_AX {
            self.transient.forget_stamp();
        }
        self.buffer_mut(self.stamp_buffer(mode)).fill(0.);
    }

    fn load_dae_stamp(&mut self, time: f64, flags: u32, mode: EvalMode) -> Result<()> {
        self.load_stamp(flags, mode);
        if mode == EvalMode::NoiseSources {
            return Ok(());
        }
        self.stamp_delays(time, flags, mode)
    }

    // Load the stamp from the current native instance without advancing it.
    fn load_stamp(&mut self, flags: u32, mode: EvalMode) {
        let (inst, model) = self.data();
        // Pointer targets survive residual-only passes and are reconstructed
        // from the current binding on restore, never from snapshot addresses.
        if !mode.residual_only() && self.combined != matches!(mode, EvalMode::Combined(_)) {
            self.combined = !self.combined;
            self.rebind();
        }
        self.clear_stamp(mode);
        let m = &self.lib.models[self.id as usize];
        let l = &m.layout;
        // SAFETY: The descriptor fixes the callback types and node counts. Layout reserves the
        // ground sentinel and one slot per Jacobian entry. Direct values have checked type,
        // alignment and blob extent.
        unsafe {
            for j in 0..2 {
                (m.residual[j])(inst, model, self.storage.buffer_ptr(l.residual[j]));
                if flags & ENABLE_LIM != 0
                    && let Some(load) = m.limit[j]
                {
                    load(inst, model, self.storage.buffer_ptr(l.lim[j]))
                }
            }
            if !mode.residual_only() {
                match &m.jacobian {
                    JacobianSource::Loaders(jr, jq) => {
                        jr(inst, model);
                        if let EvalMode::Combined(k) = mode {
                            jq(inst, model, k);
                        } else if mode != EvalMode::StaticNewton {
                            jq(inst, model, 1.0);
                        }
                    }
                    JacobianSource::Values(values) => {
                        // The loader validated both allocation bounds, real
                        // types and alignment. Skip absent values and static Q.
                        let read = |kind, off| {
                            let base = if kind == PARA_KIND_MODEL { model } else { inst };
                            base.byte_add(off as usize).cast::<f64>().read()
                        };
                        for (i, v) in values.iter().enumerate() {
                            if v.resist_off != u32::MAX {
                                self.storage
                                    .buffer_ptr(l.jac[0])
                                    .add(i)
                                    .write(read(v.resist_flags, v.resist_off));
                            }
                            if mode != EvalMode::StaticNewton && v.react_off != u32::MAX {
                                self.storage
                                    .buffer_ptr(l.jac[1])
                                    .add(i)
                                    .write(read(v.react_flags, v.react_off));
                            }
                        }
                    }
                }
                if !matches!(mode, EvalMode::Combined(_) | EvalMode::StaticNewton)
                    && let Some(junctions) = &self.junctions
                {
                    let jq = std::slice::from_raw_parts_mut(
                        self.storage.buffer_ptr(l.jac[1]),
                        l.jac[1].len,
                    );
                    junctions.stamp(&self.scatter, self.storage.values(self.prev_solve()), jq);
                }
            }
        }
    }
}

/// Central finite difference of a scalar real parameter on one device. Each
/// side owns independent instance storage with the original wiring.
pub struct ParamProbe {
    plus: OsdiArena,
    minus: OsdiArena,
    span: f64,
    partials: Vec<(f64, f64)>,
}

impl ParamProbe {
    /// `step` is the absolute perturbation in native parameter units. Setup is
    /// performed once per sign, including collapse and Jacobian pointer binding.
    pub fn new(base: &mut OsdiArena, name: &str, step: f64) -> Result<Self> {
        Self::new_scoped(base, ParamScope::Instance, name, step)
    }

    /// Model perturbations apply only to this instance. Each sign replays the
    /// model card into private storage and runs model setup before instance setup.
    pub fn new_scoped(
        base: &mut OsdiArena,
        scope: ParamScope,
        name: &str,
        step: f64,
    ) -> Result<Self> {
        if !base.purity_report().periodic_memoryless() {
            return Err(invalid("parameter probe requires a memoryless device"));
        }
        let nominal = base.get_real_param(scope, name)?;
        let (hi, lo) = (nominal + step, nominal - step);
        let span = hi - lo;
        if !(hi > nominal && lo < nominal && span.is_finite()) {
            return Err(invalid(format!("invalid probe step for {name}")));
        }
        let shadow = |v| {
            let mut b = match scope {
                ParamScope::Instance => base.instance_template().instance()?,
                ParamScope::Model => {
                    // A native blob may contain pointers. Clone the inputs (including
                    // owned strings and given flags), then regenerate derived fields.
                    let mut b = base
                        .lib
                        .instance_with_config(&base.model().name, base.config)?;
                    let t = base.configured_model.tolerances;
                    b.set_newton_tolerances(
                        f64::from_bits(t.reltol),
                        f64::from_bits(t.abstol),
                        f64::from_bits(t.vntol),
                    )?;
                    b.set_sim_limits(f64::from_bits(t.epsmin), f64::from_bits(t.ini_lim))?;
                    let opts = base.configured_model.bypass;
                    b.set_bypass_options(f64::from_bits(opts.radius_uv), opts.history_free)?;
                    for input in &base.configured_model.settings {
                        b.apply(input.clone())?;
                    }
                    b
                }
            };
            b.set_entity_seed(base.entity_seed());
            for input in &base.settings {
                b.apply(input.clone())?;
            }
            b.set_real_param(scope, name, v)?;
            if scope == ParamScope::Model {
                // Keep both signs out of the library's shared model cache.
                let mut key = ModelKey::default();
                key.normalize(
                    base.id as usize,
                    base.tnom,
                    base.gmin,
                    b.0.configured_model.tolerances,
                    &b.0.configured_model.settings,
                    &mut Vec::new(),
                );
                b.0.setup_private_model(&key)?;
            }
            let a = b.setup_with_gmin(
                base.temperature,
                &base.scatter.terminals,
                base.scatter.first_internal,
                base.tnom,
                base.gmin,
                None,
            )?;
            if a.scatter.node_mapping != base.scatter.node_mapping
                || a.scatter.local_to_external != base.scatter.local_to_external
            {
                return Err(invalid(format!("probe changes node mapping for {name}")));
            }
            if !a.purity_report().periodic_memoryless() {
                return Err(invalid(format!("probe changes device purity for {name}")));
            }
            Ok(a)
        };
        Ok(Self {
            plus: shadow(hi)?,
            minus: shadow(lo)?,
            span,
            partials: vec![(0., 0.); base.active_nodes()],
        })
    }

    /// Global index of each compact local voltage and residual row.
    pub fn rows(&self) -> &[u32] {
        &self.plus.scatter.local_to_external
    }

    /// Unlimited transient partials (df/dp, dq/dp) at fixed time and local bias.
    pub fn partial(&mut self, voltages: &[f64], time: f64) -> Result<&[(f64, f64)]> {
        self.eval(voltages, time, ANALYSIS_TRAN)
    }

    /// Partials at an unlimited DC operating point.
    pub fn dc_partial(&mut self, voltages: &[f64], time: f64) -> Result<&[(f64, f64)]> {
        self.eval(voltages, time, ANALYSIS_DC | ANALYSIS_STATIC)
    }

    fn eval(&mut self, voltages: &[f64], time: f64, flags: u32) -> Result<&[(f64, f64)]> {
        let p = self
            .plus
            .eval_dae_with_gmin(voltages, time, flags, self.plus.gmin, false)?;
        let m = self
            .minus
            .eval_dae_with_gmin(voltages, time, flags, self.minus.gmin, false)?;
        for (i, (df, dq)) in self.partials.iter_mut().enumerate() {
            *df = (p.f[i] - m.f[i]) / self.span;
            *dq = (p.q[i] - m.q[i]) / self.span;
            if !df.is_finite() || !dq.is_finite() {
                return Err(invalid("non-finite parameter partial"));
            }
        }
        Ok(&self.partials)
    }
}

#[test]
fn normalized_model_key_reuses_capacity_without_stale_or_rounded_values() {
    let real = |id, v: f64| Setting {
        scope: ParamScope::Model,
        param: Parameter {
            structural: false,
            id,
            flags: PARA_TY_REAL,
            len: 0,
        },
        value: Value::Real(v.to_bits()),
    };
    let mut key = ModelKey::default();
    let mut order = Vec::new();
    let tolerances = SimTolerances::default();
    let inputs = [real(2, 5.), real(1, -0.), real(2, 7.)];
    key.normalize(0, 300., 0., tolerances, &inputs, &mut order);
    let original = key.clone();
    let buffers = (key.settings.as_ptr(), order.as_ptr());
    key.normalize(
        0,
        300.,
        0.,
        tolerances,
        &[real(2, 7.), real(1, -0.)],
        &mut order,
    );
    assert!(key == original);
    key.normalize(
        0,
        300.,
        0.,
        tolerances,
        &[real(1, 0.), real(2, 7.)],
        &mut order,
    );
    assert!(key != original);
    key.normalize(0, 300., -0., tolerances, &inputs, &mut order);
    assert!(key != original);
    key.normalize(0, 300_f64.next_up(), 0., tolerances, &inputs, &mut order);
    assert!(key != original);
    key.normalize(0, 300., 0., tolerances, &[], &mut order);
    assert!(order.is_empty());
    let empty_card = key.clone();
    let other = SimTolerances {
        reltol: 2e-4_f64.to_bits(),
        ..tolerances
    };
    key.normalize(0, 300., 0., other, &[], &mut order);
    assert!(key != empty_card);
    assert!(key.settings.is_empty());
    assert_eq!(buffers, (key.settings.as_ptr(), order.as_ptr()));
}

#[test]
fn compact_arena_preserves_cache_line_alignment() {
    assert_eq!(align_of::<OsdiArena>(), 64);
    assert!(
        size_of::<OsdiArena>() <= 192,
        "{} bytes",
        size_of::<OsdiArena>()
    );
}

#[cfg(test)]
mod batch_tests;

#[cfg(test)]
mod bsim4_tests;

#[cfg(test)]
#[path = "../tests/support/ax_resident.rs"]
mod ax_resident_tests;

#[cfg(test)]
fn load_berkeley_fixture(dir: &std::path::Path) -> Result<Arc<OsdiLibrary>> {
    // SAFETY: this fixture builds the pinned Berkeley adapter locally.
    unsafe { OsdiLibrary::load(dir.join("bsim4_ecl.osdi")) }
}

#[test]
fn bsim4_bypass_is_bit_identical_across_worker_counts() -> Result<()> {
    let Some(dir) = bsim4_tests::fixtures() else {
        return Ok(());
    };
    let lib = load_berkeley_fixture(dir)?;
    let run = |workers: usize| -> Result<_> {
        let mut devices = Vec::new();
        let mut rows = Vec::new();
        let mut bias = Vec::new();
        for i in 0..120 {
            let mut card = lib.instance("bsim4_ecl")?;
            card.set_int_param(ParamScope::Model, "rbodymod", 1)?;
            devices.push(card.setup(300.15, &[0, 1, 2, 3], 4)?);
            let base = bias.len() as u32;
            rows.push([0, 1, 2, 3, 4, 5, 6].map(|j| base + j));
            let d = 0.5 + f64::from(i % 8) / 32.;
            // Mix exact cutoff, off pass gates, edge blends and interior loads.
            let g = [-2., -1.2, 1., -2., 1.96, 1.][(i % 6) as usize];
            bias.extend([d, g, 0., -0.125, -0.125, -0.125, -0.125]);
        }
        let mut result = vec![Vec::new(); devices.len()];
        let width = devices.len() / workers;
        std::thread::scope(|scope| {
            for ((arenas, bindings), output) in devices
                .chunks_mut(width)
                .zip(rows.chunks(width))
                .zip(result.chunks_mut(width))
            {
                let bias = &bias;
                scope.spawn(move || {
                    let mut x = bias.clone();
                    let start: Vec<_> = arenas.iter().map(OsdiArena::snapshot).collect();
                    for (step, preset, stamp) in [
                        (0., EVAL_BYPASS_AX, MappedStamp::Newton.into()),
                        (0., EVAL_BYPASS_AX, MappedStamp::Newton.into()),
                        (5e-7, EVAL_BYPASS_AX, MappedStamp::FastResidual),
                        (2e-5, EVAL_BYPASS_MX, MappedStamp::FastResidual),
                        (0., 0, MappedStamp::Newton.into()),
                        (5e-7, EVAL_BYPASS_AX, MappedStamp::FastResidual),
                        (1e-3, EVAL_BYPASS_MX, MappedStamp::FastResidual),
                        (2e-3, EVAL_BYPASS_MX, MappedStamp::Newton.into()),
                        (2e-3, EVAL_BYPASS_MX, MappedStamp::Newton.into()),
                    ] {
                        if preset == 0 {
                            for (device, image) in arenas.iter_mut().zip(&start) {
                                device.restore(image).unwrap();
                            }
                        }
                        for binding in bindings {
                            let gate = binding[1] as usize;
                            x[gate] = bias[gate] + step;
                        }
                        OsdiArena::eval_batch_impl(
                            arenas.iter_mut().enumerate(),
                            &x,
                            |i| Ok(&bindings[i]),
                            0.,
                            ANALYSIS_TRAN | preset,
                            1e-12,
                            stamp,
                            BatchPolicy::Berkeley,
                            |i, out| output[i].push(crate::mock::fingerprint(out)),
                        )
                        .unwrap();
                        for (device, samples) in arenas.iter().zip(output.iter_mut()) {
                            samples
                                .last_mut()
                                .unwrap()
                                .extend(device.state_slice().iter().map(|value| value.to_bits()));
                        }
                    }
                });
            }
        });
        let mut counts = [0u64; 3];
        for device in &mut devices {
            for (count, hits) in counts.iter_mut().zip(device.take_bsim4_hits()) {
                *count += hits;
            }
            assert_eq!(device.take_bsim4_hits(), [0; 3]);
        }
        let [taylor, cutoff, table] = counts;
        assert!(taylor > 0 && cutoff > 0, "native hits {counts:?}");
        assert!(table > 0 && table <= 160, "native hits {counts:?}");
        for samples in &result {
            assert_eq!(samples[0], samples[1]);
            assert_eq!(samples[0], samples[4]);
            assert_eq!(samples[7], samples[8]);
        }
        // Step 2 uses the tangent, step 5 has the same input after
        // a checkpoint restore and must start a fresh evaluation.
        assert!(result.iter().any(|samples| samples[2] != samples[5]));
        Ok(result)
    };
    let serial = run(1)?;
    for workers in [12, 20] {
        for (i, device) in run(workers)?.iter().enumerate() {
            assert_eq!(&serial[i], device, "worker count {workers}, device {i}");
        }
    }
    Ok(())
}

#[test]
fn bsim4_fast_residual_is_local_to_each_batch() -> Result<()> {
    let Some(dir) = bsim4_tests::fixtures() else {
        return Ok(());
    };
    // SAFETY: this fixture builds the pinned Berkeley adapter locally.
    let lib = unsafe { OsdiLibrary::load(dir.join("bsim4_ecl.osdi"))? };
    let mut card = lib.instance("bsim4_ecl")?;
    card.set_int_param(ParamScope::Model, "rbodymod", 1)?;
    let mut arena = card.setup(300.15, &[0, 1, 2, 3], 4)?;
    let rows = [0, 1, 2, 3, 4, 5, 6];
    let mut changed = false;
    for i in -8..=8 {
        let d = f64::from(i) / 8.;
        let x = [d, 0.9 + d * 0.35, 0., -0.1, -0.09, -0.1, -0.12];
        let start = arena.snapshot();
        let mut sample = |stamp: BatchStamp| -> Result<_> {
            arena.restore(&start)?;
            let mut result = None;
            OsdiArena::eval_batch_impl(
                std::iter::once((0, &mut arena)),
                &x,
                |_| Ok(&rows),
                0.,
                ANALYSIS_TRAN,
                1e-12,
                stamp,
                BatchPolicy::Berkeley,
                |_, out| {
                    assert!(out.jr.is_empty() && out.jq.is_empty() && !out.limited);
                    let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
                    result = Some((bits(out.f), bits(out.q)));
                },
            )?;
            Ok(result.unwrap())
        };
        let ordinary = sample(MappedStamp::Residual.into())?;
        let fast = sample(MappedStamp::FastResidual)?;
        assert_eq!(ordinary, sample(MappedStamp::Residual.into())?);
        assert_eq!(ordinary.1, fast.1);
        changed |= ordinary.0 != fast.0;
    }
    assert!(changed);
    Ok(())
}

#[cfg(test)]
pub(crate) mod setup_tests {
    use super::*;
    use crate::mock;
    use std::sync::OnceLock;

    fn setup_fixture(flags: &[&str]) -> Result<Arc<OsdiLibrary>> {
        compile_fixture("mock_setup.c", flags)
    }

    pub(crate) fn compile_fixture(source: &str, flags: &[&str]) -> Result<Arc<OsdiLibrary>> {
        let dir = mock::build_dir();
        mock::compile(&dir, source, "setup", flags, true);
        // SAFETY: these fixtures only inject malformed metadata,
        // without accessing invalid pointers or reading invalid bools.
        unsafe { OsdiLibrary::load(dir.join("setup.osdi")) }
    }

    #[test]
    fn nonlinear_diagonal_charge_matches_its_local_derivative() -> Result<()> {
        let lib = compile_fixture("mock_storage.c", &[])?;
        for pins in [[0, 0, 0, GROUND], [GROUND, GROUND, 0, GROUND]] {
            let mut arena = lib.instance("storage")?.setup(300., &pins, 1)?;
            let report = PurityReport::probe_at(&mut arena, &[0.05], &[0.75], 1e-9)?;
            report.require_charge_conservation()?;
            arena.qualify()?;
        }
        Ok(())
    }

    fn guarded_storage(flag: &str) -> Result<OsdiArena> {
        let lib = compile_fixture("mock_storage.c", &[flag])?;
        let builder = lib.instance("storage")?;
        builder.setup_native(300., &[GROUND, GROUND, 0, GROUND], 1, 300.15, 1e-12)
    }

    #[test]
    fn stopped_refinement_preserves_finite_slope_after_nonfinite_sample() -> Result<()> {
        let mut arena = guarded_storage("-DGUARDED_COLUMN")?;
        let err = arena.qualify().unwrap_err();
        assert!(
            matches!(&err, OsdiError::QualificationFailed { reason, .. }
                if reason.contains("dF/dV row 0 col 0: stamped 0e0, refined FD 1e0")),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn stopped_refinement_preserves_isolated_capacitance_error() -> Result<()> {
        let mut arena = guarded_storage("-DGUARDED_DIAGONAL")?;
        let report = PurityReport::probe(&mut arena, 1e-9)?;
        assert!(!report.charge_conserved, "{report:?}");
        assert!((report.max_col_sum - 1.0075e-12).abs() < 1e-18);
        Ok(())
    }

    #[test]
    fn smooth_diagonal_charge_needs_a_smaller_centered_step() -> Result<()> {
        let lib = compile_fixture("mock_storage.c", &["-DSMOOTH_STEP"])?;
        for scale in [1, 2, 3] {
            let mut builder = lib.instance("storage")?;
            builder.set_int_param(ParamScope::Model, "scale", scale)?;
            let mut arena =
                builder.setup_native(300., &[GROUND, GROUND, 0, GROUND], 1, 300.15, 1e-12)?;
            let report = PurityReport::probe_at(&mut arena, &[0.05], &[0.75], 1e-9)?;
            assert_eq!(report.charge_conserved, scale == 1, "{report:?}");
            assert_eq!(arena.qualify().is_ok(), scale == 1);
        }
        Ok(())
    }

    #[test]
    fn missing_or_reversed_diagonal_capacitance_fails_purity_and_qualification() -> Result<()> {
        let lib = compile_fixture("mock_storage.c", &[])?;
        for pins in [[0, 0, 0, GROUND], [GROUND, GROUND, 0, GROUND]] {
            for scale in [2, 3] {
                let mut builder = lib.instance("storage")?;
                builder.set_int_param(ParamScope::Model, "scale", scale)?;
                let mut arena = builder.setup_native(300., &pins, 1, 300.15, 1e-12)?;
                let report = PurityReport::probe_at(&mut arena, &[0.05], &[0.75], 1e-9)?;
                assert!(!report.charge_conserved, "{pins:?} scale {scale}");
                assert!(matches!(
                    arena.qualify(),
                    Err(OsdiError::QualificationFailed { .. })
                ));
            }
        }
        Ok(())
    }

    #[test]
    fn static_newton_hides_poisoned_jq_until_a_dynamic_load() -> Result<()> {
        let lib = compile_fixture("mock_mos4.c", &[])?;
        let run = |poison: f64, native| -> Result<_> {
            let mut card = lib.instance("mos4")?;
            card.set_real_param(ParamScope::Instance, "rd", 0.)?;
            let mut a = card.setup(300., &[0, 1, GROUND, GROUND], 2)?;
            let jq = a.model().layout.jac[1];
            let mut bits = Vec::new();
            for next in [ANALYSIS_AC, ANALYSIS_TRAN, ANALYSIS_NOISE] {
                a.buffer_mut(jq).fill(poison);
                for flags in [ANALYSIS_DC | ANALYSIS_STATIC, next] {
                    let dc = flags & ANALYSIS_STATIC != 0;
                    OsdiArena::eval_mapped_batch_with_native(
                        std::slice::from_mut(&mut a),
                        &[0.25, 0.75],
                        std::iter::once(&[0, 1][..]),
                        0.,
                        flags,
                        1e-12,
                        MappedStamp::Newton,
                        native,
                        |out| {
                            assert!(out.q.iter().any(|&v| v != 0.));
                            assert_eq!(out.jq.len(), jq.len);
                            assert_eq!(out.jq.iter().all(|v| v.to_bits() == 0), dc);
                            for &v in out.f.iter().chain(out.q).chain(out.jr).chain(out.jq) {
                                assert!(v.is_finite());
                                bits.push(v.to_bits());
                            }
                        },
                    )?;
                    if dc {
                        assert!(
                            a.storage
                                .values(jq)
                                .iter()
                                .all(|v| v.to_bits() == poison.to_bits())
                        );
                    }
                }
            }
            Ok(bits)
        };
        let reference = run(0., false)?;
        for native in [false, true] {
            assert_eq!(run(f64::NAN, native)?, reference);
        }
        Ok(())
    }

    #[test]
    fn ambiguous_flow_noise_uses_effective_multiplicity_after_setup() -> Result<()> {
        let lib = compile_fixture("mock_compat.c", &["-DTHERMAL_NOII"])?;
        let mut lib = Arc::into_inner(lib).unwrap();
        // Give the thermal flow source the metadata of a switched branch.
        lib.models[0].flow_residual[2] = FlowResidual::Ambiguous;
        let lib = Arc::new(lib);
        let card = || -> Result<_> {
            let mut b = lib.instance("PSP103_mock")?;
            b.set_real_param(ParamScope::Model, "m", 4.)?;
            Ok(b)
        };
        let bias = [0.5, 0., 0.];
        let mut scaled = card()?.setup(300., &[0, 1], 2)?;
        scaled.eval(&bias, 0., ANALYSIS_DC)?;
        assert!(matches!(
            scaled.noise_tape(&bias, &[1.]),
            Err(OsdiError::UnsupportedFeature(message))
                if message.contains("flow(NOII)") && message.contains("$mfactor")
        ));
        assert!(matches!(
            scaled.white_noise(&bias, 0.),
            Err(OsdiError::UnsupportedFeature(_))
        ));
        let mut single = card()?;
        single.set_real_param(ParamScope::Instance, "m", 1.)?;
        let mut single = single.setup(300., &[0, 1], 2)?;
        let power = 4. * 1.380649e-23 * 300.;
        assert_eq!(single.spectral_noise(&bias, 1.)?[0], (2, GROUND, power));
        Ok(())
    }

    fn resistor() -> InstanceBuilder {
        static LIB: OnceLock<Arc<OsdiLibrary>> = OnceLock::new();
        let lib = LIB.get_or_init(|| setup_fixture(&[]).unwrap());
        lib.instance("resistor").unwrap()
    }

    #[test]
    fn inspection_and_good_sibling_leave_required_models_unconfigured() -> Result<()> {
        let lib = setup_fixture(&["-DVERSION_04", "-DREQUIRED_R"])?;
        assert_eq!(
            lib.model_info().map(|m| m.name).collect::<Vec<_>>(),
            ["resistor", "unguarded", "good"]
        );
        assert_eq!(
            lib.parameter_scope("resistor", "r"),
            Some(ParamScope::Model)
        );
        // All three setup_model callbacks succeed, even when setup_instance
        // or evaluation would fail. Swallowing those errors leaves cache keys.
        assert!(lib.configured.lock().unwrap().models.is_empty());
        let mut good = lib.instance("good")?.setup(300.15, &[0, GROUND], 1)?;
        assert_eq!(good.eval(&[1.], 0., ANALYSIS_DC)?.f, [0.001]);
        let cards = lib.configured.lock().unwrap();
        assert_eq!(cards.models.len(), 1);
        assert_eq!(
            cards.models.keys().next().unwrap().descriptor,
            good.id as usize
        );
        Ok(())
    }

    #[test]
    fn required_parameters_are_checked_on_the_configured_card() -> Result<()> {
        let lib = setup_fixture(&["-DVERSION_04", "-DREQUIRED_R", "-DCARD_WRONG_G"])?;
        let cache = QualificationCache::default();
        let setup = |b: InstanceBuilder| b.setup_cached(300.15, &[0, 1], 2, 300.15, 1e-12, &cache);
        assert!(matches!(
            setup(lib.instance("resistor")?),
            Err(OsdiError::SetupFailed {
                stage: "instance",
                flags: EVAL_RET_FLAG_FATAL,
                ..
            })
        ));
        assert!(matches!(
            setup(lib.instance("unguarded")?),
            Err(OsdiError::NonFiniteStamp { model, .. }) if model == "unguarded"
        ));
        let mut bad = lib.instance("resistor")?;
        bad.set_param_numeric(ParamScope::Model, "r", 1000.)?;
        bad.set_param_numeric(ParamScope::Model, "scale", 2.)?;
        assert!(matches!(
            setup(bad),
            Err(OsdiError::QualificationFailed { model, reason })
                if model == "resistor" && reason.contains("dF/dV")
        ));
        assert_eq!(cache.report_count(), 0);
        for name in ["good", "resistor", "unguarded"] {
            let mut b = lib.instance(name)?;
            if name != "good" {
                b.set_param_numeric(ParamScope::Model, "r", 1000.)?;
            }
            assert_eq!(
                setup(b)?.eval(&[1., 0.], 0., ANALYSIS_DC)?.f,
                [0.001, -0.001]
            );
        }
        Ok(())
    }

    #[test]
    fn instance_override_applies_before_setup_and_qualification() -> Result<()> {
        let lib = setup_fixture(&["-DVERSION_04", "-DREQUIRED_R"])?;
        let cache = QualificationCache::default();
        let setup = |label: Option<&str>| {
            let mut card = lib.instance("resistor")?;
            card.set_param_numeric(ParamScope::Model, "r", 1000.)?;
            // The card requests a short across two distinct terminals.
            card.set_string_param(ParamScope::Model, "label", "short")?;
            if let Some(value) = label {
                card.set_string_param(ParamScope::Instance, "label", value)?;
            }
            card.setup_cached(300.15, &[0, GROUND], 1, 300.15, 1e-12, &cache)
        };
        let mut arena = setup(Some("open"))?;
        assert_eq!(arena.eval(&[1.], 0., ANALYSIS_DC)?.f, [0.001]);
        assert!(matches!(setup(None), Err(OsdiError::UnsupportedFeature(_))));
        assert_eq!(cache.report_count(), 1);
        Ok(())
    }

    #[test]
    fn case_folded_opvars_and_inputs_keep_independent_aliases() -> Result<()> {
        use ParamScope::*;
        let lib = setup_fixture(&["-DCASE_COLLISION", "-DSIGMA_PROBE"])?;
        assert_eq!(lib.model_info().next().unwrap().opvars[0].name, "r");
        assert_eq!(lib.parameter_scope("resistor", "r"), Some(Model));
        assert_eq!(lib.parameter_id("resistor", "Resistance"), Some(1));
        assert_eq!(lib.parameter_scope("resistor", "SIGMA"), Some(Instance));
        let mut b = lib.instance("resistor")?;
        b.set_param_numeric(Model, "R", 500.)?;
        b.set_real_param(Instance, "sigma", 7.)?;
        assert!(b.set_real_param(Instance, "r", 1.).is_err());
        assert!(b.set_real_param(Model, "amps", 1.).is_err());
        let mut a = b.setup(300.15, &[0, GROUND], 1)?;
        assert_eq!(a.get_real_param(Model, "resistance")?, 500.);
        assert_eq!(a.get_real_param(Instance, "SIGMA")?, 7.);
        assert_eq!(a.eval(&[1.], 0., ANALYSIS_DC)?.f, [0.002]);
        assert_eq!(a.get_opvar("r")?, 0.002);
        assert_eq!(
            a.dc_opvars(&[2.], ["R", "resistance", "sigma", "amps"])?,
            [Some(0.004); 4]
        );
        Ok(())
    }

    #[test]
    fn invalid_is_flow_bytes_are_rejected_at_load() {
        for byte in [2, 255] {
            assert_eq!(
                setup_fixture(&[&format!("-DBAD_IS_FLOW={byte}")]).err(),
                Some(OsdiError::InvalidDescriptor(format!(
                    "invalid is_flow {byte} for n"
                )))
            );
        }
    }

    #[test]
    fn setup_rejects_a_configured_short_across_distinct_terminals() {
        let setup = |pins: &[u32]| {
            let mut b = resistor();
            b.set_string_param(ParamScope::Instance, "label", "short")
                .unwrap();
            b.setup(300., pins, 2)
        };
        let tied = setup(&[0, 0]).unwrap();
        assert_eq!(tied.collapsed_pairs(), [(0, 1)]);
        assert!(matches!(
            setup(&[0, 1]),
            Err(OsdiError::UnsupportedFeature(_))
        ));
        assert!(matches!(
            setup(&[0, GROUND]),
            Err(OsdiError::UnsupportedFeature(_))
        ));
        assert_eq!(
            resistor().setup(300., &[0, 1], 2).unwrap().active_nodes(),
            2
        );
    }

    #[test]
    fn collapse_of_an_omitted_terminal_reuses_the_wired_slot() -> Result<()> {
        for pin in [17, GROUND] {
            // Keep the uncollapsed scatter map alive while changing only the flag.
            let separate = resistor().setup(300., &[pin], 18)?;
            assert_eq!(separate.scatter().external_node(1)?, 18);
            let mut builder = resistor();
            builder.set_string_param(ParamScope::Instance, "label", "short")?;
            let mut short = builder.setup(300., &[pin], 18)?;
            assert_eq!(short.collapsed_pairs(), [(0, 1)]);
            assert_eq!(short.scatter().external_node(1)?, pin);
            if pin == GROUND {
                assert_eq!(short.active_nodes(), 0);
                assert!(short.eval(&[], 0., ANALYSIS_DC)?.f.is_empty());
                assert!(short.scatter().active_jacobian_indices().next().is_none());
            } else {
                assert_eq!(short.scatter().local_to_external, [pin]);
                assert_eq!(short.scatter().jacobian, [(0, 0); 4]);
                let out = short.eval(&[-0.], 0., ANALYSIS_DC)?;
                assert_eq!(out.f, [0.]);
                assert_eq!(out.jr, [0.001, -0.001, -0.001, 0.001]);
                assert_eq!(
                    short.snapshot().prev_solve()[0].to_bits(),
                    (-0.0_f64).to_bits()
                );
            }
            assert!(separate.collapsed_pairs().is_empty());
        }
        Ok(())
    }

    fn setup_error(scope: ParamScope, label: &str) -> OsdiError {
        let mut b = resistor();
        b.set_string_param(scope, "label", label).unwrap();
        b.setup(300., &[0, 1], 2).err().unwrap()
    }

    const STAGES: [(ParamScope, &str); 2] = [
        (ParamScope::Model, "model"),
        (ParamScope::Instance, "instance"),
    ];

    fn mos4() -> Arc<OsdiLibrary> {
        let dir = mock::build_dir();
        mock::compile(&dir, "mock_mos4.c", "mos4", &[], true);
        load_mos4(&dir)
    }

    #[test]
    fn primary_slab_groups_storage_without_permuting_callbacks() -> Result<()> {
        let lib = mos4();
        let mut slab = InstanceSlab::new(&lib, "mos4", 2)?;
        let a = slab.take(None)?.setup(300., &[0, 1, 2, 3], 4)?;
        let ta = a.instance_template();
        let second = slab.take(Some(&ta))?.setup(300., &[0, 1, 2, 3], 4)?;
        assert!(slab.take(None).is_err());
        let adjacent = |x: &OsdiArena, y: &OsdiArena| {
            assert!(Arc::ptr_eq(&x.storage.memory, &y.storage.memory));
            let l = &x.model().layout;
            assert_eq!(
                y.storage.native_base,
                x.storage.native_base + l.native_stride
            );
            assert_eq!(y.storage.stamp_base, x.storage.stamp_base + l.stamp_stride);
        };
        adjacent(&a, &second);

        let mut other = lib.instance("mos4")?;
        other.set_real_param(ParamScope::Model, "w", 2e-6)?;
        let other = other.setup(300., &[0, 1, 2, 3], 4)?;
        let tb = other.instance_template();
        assert!(!Arc::ptr_eq(&ta.model, &tb.model));
        let templates = [&ta, &tb, &ta, &tb];
        let bound = InstanceTemplate::grouped_builders(templates.into_iter())?
            .map(|builder| builder.setup(300., &[0, 1, 2, 3], 4))
            .collect::<Result<Vec<_>>>()?;
        for (arena, t) in bound.iter().zip(templates) {
            assert!(Arc::ptr_eq(&arena.configured_model, &t.model));
        }
        adjacent(&bound[0], &bound[2]);
        adjacent(&bound[1], &bound[3]);
        Ok(())
    }

    #[test]
    fn state_slice_borrows_the_active_buffer_across_evaluation_and_restore() -> Result<()> {
        assert!(resistor().setup(300., &[0, 1], 2)?.state_slice().is_empty());
        let mut arena = mos4().instance("mos4")?.setup(300., &[0, 1, 2, 3], 4)?;
        let initial = arena.state_slice().as_ptr();
        arena.eval(&[0.8, 1.25, 0., 0.], 0., ANALYSIS_DC)?;
        assert_eq!(arena.state_slice(), [1.25]);
        assert_ne!(arena.state_slice().as_ptr(), initial);
        let saved = arena.snapshot();
        arena.eval(&[0.8, 0.75, 0., 0.], 0., ANALYSIS_DC)?;
        assert_eq!(arena.state_slice(), [0.75]);
        assert_eq!(arena.state_slice().as_ptr(), initial);
        arena.restore(&saved)?;
        assert_eq!(arena.state_slice(), saved.state_values());
        assert_eq!(arena.state_slice().as_ptr(), initial);
        Ok(())
    }

    pub(super) fn load_mos4(dir: &std::path::Path) -> Arc<OsdiLibrary> {
        try_load_mos4(dir).unwrap()
    }

    fn try_load_mos4(dir: &std::path::Path) -> Result<Arc<OsdiLibrary>> {
        // SAFETY: the fixture uses scalar state and descriptor-declared pointers.
        unsafe { OsdiLibrary::load(dir.join("mos4.osdi")) }
    }

    #[test]
    fn unwrapped_library_blocks_atomic_replacement_until_unloaded() {
        let dir = mock::build_dir();
        mock::compile(&dir, "mock_mos4.c", "mos4", &[], true);
        let path = dir.join("mos4.osdi");
        let resident = Arc::into_inner(load_mos4(&dir)).unwrap();
        // A second wrapper can come and go while the first handle is resident.
        drop(load_mos4(&dir));
        mock::compile(
            &dir,
            "mock_mos4.c",
            "new",
            &["-DPSP_MISMATCH_FIXTURE"],
            true,
        );
        let old = resident.sha256().unwrap().to_owned();
        let replace = || std::fs::rename(dir.join("new.osdi"), &path);
        // The loader holds the private copy, so the original can be
        // replaced on Windows too. Its digest stays pinned while in use.
        replace().unwrap();
        assert!(matches!(try_load_mos4(&dir), Err(OsdiError::LoadFailed(_))));
        assert!(OsdiLibrary::file_sha256(&path).is_err());
        drop(resident);
        let new = load_mos4(&dir);
        assert_ne!(new.sha256(), Some(old.as_str()));
        assert_eq!(new.model_names().next(), Some("psp103va"));
    }

    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    #[test]
    fn nodelete_image_cannot_acquire_replacement_digests() {
        let dir = mock::build_dir();
        mock::compile(&dir, "mock_mos4.c", "mos4", &["-Wl,-z,nodelete"], true);
        let path = dir.join("mos4.osdi");
        let old = load_mos4(&dir);
        let digest = old.sha256().unwrap().to_owned();
        drop(old); // glibc retains this mapping even after the last dlclose.
        assert_eq!(load_mos4(&dir).sha256(), Some(digest.as_str()));
        let other = mock::build_dir();
        mock::compile(
            &other,
            "mock_mos4.c",
            "mos4",
            &["-DPSP_MISMATCH_FIXTURE"],
            true,
        );
        assert_eq!(load_mos4(&other).model_names().next(), Some("psp103va"));
        mock::compile(&dir, "mock_mos4.c", "new", &[], true);
        std::fs::rename(dir.join("new.osdi"), &path).unwrap();
        assert_ne!(OsdiLibrary::file_sha256(&path).unwrap(), digest);
        assert!(matches!(try_load_mos4(&dir), Err(OsdiError::LoadFailed(_))));
    }

    #[test]
    fn invalid_integer_inputs_preserve_the_last_setting() {
        let mut b = mos4().instance("mos4").unwrap();
        let name = "stateful_mode";
        for (scope, _) in STAGES {
            b.set_int_param(scope, name, i32::MIN).unwrap();
            assert_eq!(b.get_int_param(scope, name), Ok(i32::MIN));
            b.set_param_numeric(scope, name, f64::from(i32::MAX))
                .unwrap();
            for input in [
                f64::NAN,
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::from(i32::MIN).next_down(),
                f64::from(i32::MAX).next_up(),
                f64::from(i32::MIN) - 1.,
                f64::from(i32::MAX) + 1.,
                1.5,
            ] {
                assert!(matches!(
                    b.set_param_numeric(scope, name, input),
                    Err(OsdiError::InvalidIntegerParam { scope: s, name: n, value })
                        if s == scope && n == name && value.to_bits() == input.to_bits()
                ));
                assert_eq!(b.get_int_param(scope, name), Ok(i32::MAX));
            }
        }
    }

    #[test]
    fn embedded_nul_reports_byte_offset_and_preserves_string() {
        let mut b = resistor();
        for (scope, _) in STAGES {
            let label = "résistance Ω";
            b.set_string_param(scope, "label", label).unwrap();
            assert_eq!(
                b.set_string_param(scope, "label", "Ω\0suffix"),
                Err(OsdiError::ParamStringNul {
                    scope,
                    name: "label".into(),
                    position: 2,
                })
            );
            assert_eq!(b.get_string_param(scope, "label").unwrap(), label);
        }
    }

    #[test]
    fn vector_indices_are_checked_before_scalar_access() {
        let mut lib = Arc::into_inner(mos4()).unwrap();
        // Give the scalar rd slot a vector alias in Rust metadata only.
        let params = &mut lib.models[0].params;
        params.insert(
            "weights".into(),
            Parameter {
                len: 2,
                ..params["rd"]
            },
        );
        let mut b = Arc::new(lib).instance("mos4").unwrap();
        for (scope, _) in STAGES {
            b.set_real_param(scope, "rd", -0.).unwrap();
            for index in ["2", "-1", "4294967296"] {
                let name = format!("Weights[{index}]");
                let error = OsdiError::InvalidParamIndex {
                    scope,
                    name: "Weights".into(),
                    index: index.into(),
                    len: 2,
                };
                assert_eq!(b.set_param_numeric(scope, &name, 1.), Err(error.clone()));
                assert_eq!(b.set_real_param(scope, &name, 1.), Err(error.clone()));
                assert_eq!(b.get_real_param(scope, &name), Err(error));
            }
            assert!(matches!(
                b.set_real_param(scope, "weights[1]", 1.),
                Err(OsdiError::UnsupportedFeature(_))
            ));
            assert_eq!(
                b.get_real_param(scope, "rd").unwrap().to_bits(),
                (-0_f64).to_bits()
            );
        }
    }

    #[test]
    fn out_of_bounds_preserves_model_parameter_id() {
        let mut b = resistor();
        b.set_real_param(ParamScope::Model, "R", 0.).unwrap();
        assert_eq!(
            b.setup(300., &[0, 1], 2).err().unwrap(),
            OsdiError::SetupFailed {
                stage: "model",
                flags: 0,
                errors: vec![OsdiInitErrorReport {
                    code: INIT_ERR_OUT_OF_BOUNDS,
                    parameter_id: Some(1),
                }],
            }
        );
    }

    #[test]
    fn logged_fatal_aborts_setup_even_with_clean_status() {
        for (scope, _) in STAGES {
            assert_eq!(
                setup_error(scope, "fatal"),
                OsdiError::FatalMessage("setup aborted".into())
            );
        }
    }

    #[test]
    fn rejects_null_and_misaligned_error_arrays() {
        for (scope, stage) in STAGES {
            for reason in ["null", "misaligned"] {
                assert_eq!(
                    setup_error(scope, reason),
                    OsdiError::InvalidDescriptor(format!(
                        "{stage} setup errors: {reason} pointer with num_errors=1"
                    ))
                );
            }
        }
    }

    #[test]
    fn unknown_code_preserves_flags_and_following_error_without_reading_payload() {
        for (scope, stage) in STAGES {
            assert_eq!(
                setup_error(scope, "mixed"),
                OsdiError::SetupFailed {
                    stage,
                    flags: EVAL_RET_FLAG_FATAL,
                    errors: vec![
                        OsdiInitErrorReport {
                            code: u32::MAX,
                            parameter_id: None,
                        },
                        OsdiInitErrorReport {
                            code: INIT_ERR_OUT_OF_BOUNDS,
                            parameter_id: Some(0),
                        },
                    ],
                }
            );
        }
    }
}

#[test]
fn mixed_instance_strides_isolate_native_buffers() {
    let layouts = [
        Layout::new(17, 4, 0, 0).unwrap(),
        Layout::new(213, 8, 3, 15).unwrap(),
        Layout::new(32, 2, 1, 1).unwrap(),
    ];
    let mut batch = Batch::new(layouts.iter()).unwrap();
    let mut native = 0;
    let mut stamp = layouts.iter().map(|l| l.native_stride).sum::<usize>();
    for l in &layouts {
        let storage = batch.take(l);
        assert_eq!(storage.native_base, native);
        assert_eq!(storage.stamp_base, stamp);
        assert!(storage.ptr::<CacheLine>(0).is_aligned());
        assert!(
            storage
                .buffer_ptr(l.residual[0])
                .cast::<CacheLine>()
                .is_aligned()
        );
        let mut end = 0;
        for b in [l.solve, l.state].into_iter().flatten() {
            assert!(b.off >= end);
            assert_eq!(b.off % 16, 0);
            end = b.off + b.len * size_of::<f64>();
        }
        assert!(end <= l.native_stride);
        end = 0;
        for b in [l.residual, l.lim, l.jac].into_iter().flatten() {
            assert_eq!(b.off, end.next_multiple_of(16));
            end = b.off + b.len * size_of::<f64>();
        }
        assert_eq!(l.stamp_stride, end.next_multiple_of(64));
        native += l.native_stride;
        stamp += l.stamp_stride;
    }
    assert_eq!(stamp, batch.memory.words.len() * size_of::<CacheLine>());
    assert!(Layout::new(1, 2, usize::MAX, 1).is_err());
    assert!(Layout::new(1, 2, 0, usize::MAX).is_err());
    assert!(Layout::new(isize::MAX as usize - 127, 2, 0, 1).is_err());
    let large = Layout::new(isize::MAX as usize / 2, 2, 0, 1).unwrap();
    assert!(Batch::new([&large, &large].into_iter()).is_err());
}

#[cfg(test)]
#[path = "../../zams-solve/tests/support/osdi_dir.rs"]
mod osdi_dir;

#[test]
fn psp103_local_flicker_matches_native_spectrum() -> Result<()> {
    let path = osdi_dir::osdi_dir().join("osdi/psp103.osdi");
    if osdi_dir::configured_dir().is_none() && !path.try_exists().unwrap() {
        eprintln!("PSP103 test skipped, offline bundle unavailable");
        return Ok(());
    }
    let lib = load_psp103_fixture();
    let mut b = lib.instance("PSP103VA")?;
    b.set_int_param(ParamScope::Model, "swgeo", 0)?;
    b.set_real_param(ParamScope::Model, "nfa", 1e24)?;
    b.set_real_param(ParamScope::Model, "ef", 1.)?;
    let mut arena = b.setup(300.15, &[0, 1, 2, 3], 4)?;
    let mut bias = vec![0.; arena.active_nodes()];
    bias[..2].copy_from_slice(&[0.6, 0.9]);
    let tape = arena.noise_tape(&bias, &[1., 10.])?;
    let i = tape
        .sources()
        .iter()
        .position(|s| s.0 == "flicker")
        .unwrap();
    let (_, p, n) = tape.sources()[i];
    let power = tape.densities(0).unwrap()[i];
    assert!((power / 4.418e-19 - 1.).abs() < 1e-4, "{power}");
    let sample = arena.periodic_noise(&bias, 0.)?;
    assert!(sample.has_nonzero_colored && arena.supports_power_laws());
    assert_eq!(sample.power_laws.first(), Some(&(p, n, power, 1.)));
    assert!((power / 10. / tape.densities(1).unwrap()[i] - 1.).abs() < 1e-12);
    Ok(())
}

#[cfg(test)]
fn load_psp103_fixture() -> Arc<OsdiLibrary> {
    let path = osdi_dir::osdi_dir().join("osdi/psp103.osdi");
    // SAFETY: This opt-in test requires the trusted pinned PSP103 image.
    let lib = unsafe { OsdiLibrary::load(path) }.unwrap();
    assert!(lib.is_pinned_psp103("PSP103VA"));
    lib
}

#[test]
#[ignore = "requires third_party/osdi pinned PSP103 library"]
fn psp103_transient_residual_request_omits_both_jacobians() {
    let lib = load_psp103_fixture();
    let mut arena = lib
        .instance("PSP103VA")
        .unwrap()
        .setup(300.15, &[0, 1, 2, 3], 4)
        .unwrap();
    let jac = CALC_RESIST_JACOBIAN | CALC_REACT_JACOBIAN;
    let rhs = CALC_RESIST_LIM_RHS | CALC_REACT_LIM_RHS;
    for lim in [0, ENABLE_LIM, ENABLE_LIM | INIT_LIM] {
        let flags = ANALYSIS_TRAN | lim | jac | CALC_OP | CALC_NOISE | rhs;
        let residual = arena.dae_mode(flags, false);
        let expected = ANALYSIS_TRAN
            | lim
            | CALC_RESIST_RESIDUAL
            | CALC_REACT_RESIDUAL
            | if lim != 0 { rhs } else { 0 };
        assert!(residual.residual_only());
        assert_eq!(residual.native_flags(flags), expected);
        assert_eq!(
            arena.dae_mode(flags, true).native_flags(flags),
            expected | jac
        );
    }
    assert_eq!(
        arena.dae_mode(ANALYSIS_AC, false).native_flags(ANALYSIS_AC) & jac,
        jac
    );
    let mut v = vec![0.; arena.active_nodes()];
    v[..2].copy_from_slice(&[1., 0.8]);
    let image = arena.snapshot();
    let k = 1.23e12;
    let stamp = arena
        .eval_transient_stamp(&v, 0., ANALYSIS_TRAN, 1e-12, k)
        .unwrap();
    assert!(stamp.jq.is_empty());
    let fused = stamp.jr.to_vec();
    arena.restore(&image).unwrap();
    let split = arena
        .eval_newton_with_gmin(&v, 0., ANALYSIS_TRAN, 1e-12)
        .unwrap();
    assert!(split.jq.iter().any(|&q| q != 0.));
    for ((x, g), q) in fused.iter().zip(split.jr).zip(split.jq) {
        assert_eq!(*x, g + k * q);
    }

    // A mapped chord must compare against the previous native bias and
    // apply its correction without advancing the anchor or the epoch.
    let flags = ANALYSIS_TRAN | ENABLE_LIM;
    let rows: Vec<_> = (0..v.len() as u32).rev().collect();
    let mut x: Vec<_> = v.iter().rev().copied().collect();
    let stamp = MappedStamp::Transient(k);
    let anchor = arena
        .eval_mapped_stamp(&x, &rows, 0., flags, 1e-12, stamp)
        .unwrap();
    assert!(anchor.jq.is_empty());
    let gate = rows[1] as usize;
    x[gate] += 5e-10;
    let mut expected = vec![0.; v.len()];
    for (&(r, c), &g) in anchor.scatter.jacobian.iter().zip(anchor.jr) {
        if r != GROUND && c == 1 {
            expected[r as usize] += g * (v[1] - x[gate]);
        }
    }
    assert!(expected.iter().any(|&value| value != 0.));
    let epoch = arena.epoch;
    let chord = arena
        .eval_mapped_stamp(&x, &rows, 0., flags, 1e-12, stamp)
        .unwrap();
    assert!(
        chord
            .lim_rhs_resist
            .iter()
            .zip(expected)
            .all(|(a, b)| a.to_bits() == b.to_bits())
    );
    assert_eq!(epoch, arena.epoch);

    // Even a chord-capable model must retain its per-instance constraints.
    arena.transient = Transient::FixedIntegrals(Default::default());
    arena
        .eval_mapped_stamp(&x, &rows, 0., flags, 1e-12, stamp)
        .unwrap();
    assert!(matches!(arena.transient, Transient::FixedIntegrals(_)));
}

#[test]
#[ignore = "requires third_party/osdi"]
fn bsim4_ecl_qualification() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let dir = crate::mock::build_dir();
    let path = dir.join("bsim4_ecl.osdi");
    let mut build = std::process::Command::new(if cfg!(windows) { "python" } else { "python3" });
    build
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .arg("pdk/prepare_bsim4_ecl.py")
        .arg(osdi_dir::osdi_dir());
    assert!(build.arg(&path).status()?.success());
    // SAFETY: The test loads the adapter just built from the pinned Berkeley sources.
    let library = unsafe { OsdiLibrary::load(&path)? };
    // The full gate, access and body network needs more than the 49 core
    // entries at a single bias, including both junction capacitances.
    let mut expanded = library.instance("bsim4_ecl")?;
    for (name, value) in [("rdsmod", 1), ("rgatemod", 3), ("rbodymod", 1)] {
        expanded.set_int_param(ParamScope::Model, name, value)?;
    }
    let mut expanded = expanded.setup_native(300.15, &[0, 1, 2, 3], 4, 300.15, 1e-12)?;
    let bias = [
        0.8, 1., 0., -0.1, 0.797, -0.002, 0.999, 1., -0.099, -0.098, -0.097,
    ];
    let out = expanded.eval(&bias, 0., ANALYSIS_TRAN)?;
    let nonzero = out
        .jr
        .iter()
        .zip(out.jq)
        .filter(|&(&g, &c)| g != 0. || c != 0.)
        .count();
    assert_eq!(nonzero, 52);
    for t in [0, 1, 2] {
        for f in [0, 1] {
            let mut m = library.instance("bsim4_ecl")?;
            for (key, val) in [("tnoimod", t), ("fnoimod", f), ("binunit", t % 2 + 1)] {
                m.set_int_param(ParamScope::Model, key, val)?;
            }
            let mut a = m.setup(300.15, &[0, 1, 2, 3], 4)?;
            a.qualify()?;
            let mut scratch = StateImage::default();
            scratch.inst_bytes.push(MaybeUninit::new(1));
            a.capture(&mut scratch);
            assert!(scratch.inst_bytes.is_empty());
            assert_eq!(
                (scratch.state_values.len(), scratch.prev_solve.len()),
                (12, 11)
            );
            let mut replay = a.snapshot();
            let states = replay.state_values().as_ptr();
            a.snapshot_states_into(&mut replay);
            assert!(replay.prev_solve().is_empty());
            assert_eq!(states, replay.state_values().as_ptr());
            let saved = replay.clone();
            // An equal epoch needs no snapshot data but still ends the chord.
            a.transient = Transient::Chord(0., 1e-12, 1.);
            a.restore_image(&StateImage {
                epoch: scratch.epoch,
                ..Default::default()
            });
            assert!(matches!(a.transient, Transient::Idle));
            assert!(a.supports_bsim4_noise() && a.purity_report().limiter_replays);
            assert!(a.dae_mode(ANALYSIS_TRAN, false) == EvalMode::Residuals);
            assert_eq!(a.active_nodes(), if t == 1 { 6 } else { 4 });
            let mut v = vec![0.; a.active_nodes()];
            v[0] = 0.75;
            v[1] = 1.;
            if t == 1 {
                v[4] = v[0];
            }
            let out = a.eval(&v, 0., ANALYSIS_TRAN)?;
            let values = (out.f.to_vec(), out.q.to_vec());
            a.snapshot_states_into(&mut replay);
            assert_ne!(saved.epoch(), replay.epoch());
            assert_eq!(saved.state_values(), scratch.state_values);
            assert_eq!(replay.state_values(), a.state_values());
            let out = a.eval_dae_with_gmin(&v, 0., ANALYSIS_TRAN, 1e-12, false)?;
            assert!(values.1.iter().any(|q| q.abs() > 1e-20));
            assert!(out.jr.is_empty() && out.jq.is_empty());
            assert_eq!((out.f, out.q), (values.0.as_slice(), values.1.as_slice()));
            v[1] = 10.;
            v[3] = 1.5;
            let limited = a.eval(&v, 0., ANALYSIS_DC | ENABLE_LIM)?;
            assert!(limited.limited && limited.lim_rhs_resist.iter().any(|v| *v != 0.));
        }
    }
    drop(expanded);
    drop(library);
    // The Linux x86-64 build also publishes a v3 companion in this directory.
    std::fs::remove_dir_all(dir)?;
    Ok(())
}

// Emit the private snapshot codec alongside the generated Taylor layouts.
// Keep this macro last so only mx_hot's layout include is in its scope.
macro_rules! include {
    ("mx_layout.rs") => {
        ::core::include!("mx_layout.rs");
        impl Snapshot {
            // A disk image only records whether the anchor was certified. Never
            // let its source epoch alias a different evaluation in this arena.
            pub(super) fn rebind_generation(&mut self, epoch: u64) {
                if self.hot.generation != 0 {
                    self.hot.generation = epoch;
                }
            }

            pub(super) fn encode(&self, out: &mut Vec<u8>) {
                self.hot.anchor.encode_disk(out);
                let last = &self.hot.last;
                out.extend([
                    (self.hot.generation != 0) as u8,
                    last.valid as u8,
                    last.tangent as u8,
                    last.limiting as u8,
                    last.needs_validation as u8,
                ]);
                out.extend(last.gmin_bits.to_le_bytes());
                if last.valid {
                    mx_floats(out, last.saved.as_deref().expect("captured MX residuals"));
                }
                mx_floats(out, &self.pins);
                mx_floats(out, &self.state);
                // Reserved zero from the original V1 mirror layout.
                mx_floats(out, &[0.]);
            }

            pub(super) fn decode(
                r: &mut MxReader,
                arena: &OsdiArena,
                reference: &[u64],
            ) -> Option<Self> {
                let anchor = Anchor::decode_disk(r, arena, reference)?;
                let certified = r.flag()?;
                let valid = r.flag()?;
                let last = Published {
                    valid,
                    tangent: r.flag()?,
                    limiting: r.flag()?,
                    needs_validation: r.flag()?,
                    gmin_bits: r.finite()?.to_bits(),
                    saved: if valid {
                        Some(Box::new(r.array::<24>()?))
                    } else {
                        None
                    },
                };
                let pins = r.array()?;
                let state = r.array()?;
                if r.finite()?.to_bits() != 0 {
                    return None;
                }
                let hot = MxHot {
                    anchor,
                    last,
                    generation: certified.into(),
                };
                if ((certified || hot.last.tangent) && !hot.finite_tangent())
                    || (valid && hot.anchor.caps == 0)
                {
                    return None;
                }
                Some(Self { hot, pins, state })
            }
        }
    };
}
mod mx_hot;
