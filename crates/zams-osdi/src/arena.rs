#[path = "bsim4.rs"]
mod bsim4;

#[path = "certification.rs"]
mod certification;
pub use certification::QualificationCache;

#[path = "qualification.rs"]
mod qualification;

use crate::abi::*;
use crate::library::{Model, Parameter, invalid};
use crate::{OsdiError, OsdiInitErrorReport, OsdiLibrary, PurityReport, Result, ScatterMap};
use std::collections::HashMap;
use std::ffi::{CStr, CString, c_char};
use std::mem::MaybeUninit;
use std::ptr::{self, NonNull};
use std::sync::{Arc, Weak};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ParamScope {
    Model,
    Instance,
}

/// Cloning this image shares immutable values. Only the creating arena can import it.
#[derive(Clone, Debug)]
pub struct OsdiStateSnapshot {
    owner: Arc<()>,
    image: Arc<StateImage>,
}

#[derive(Default, Debug)]
struct StateImage {
    epoch: u64,
    inst_bytes: Vec<MaybeUninit<u8>>,
    state_values: Vec<f64>,
    prev_solve: Vec<f64>,
}
impl OsdiStateSnapshot {
    /// Unique native evaluation in this arena. Restoring a branch also
    /// restores its epoch, while future evaluations receive fresh epochs.
    pub fn epoch(&self) -> u64 {
        self.image.epoch
    }
    /// Empty for stateless instances. Otherwise padding may be uninitialized
    /// and declared pointer slots are zeroed.
    pub fn inst_bytes(&self) -> &[MaybeUninit<u8>] {
        &self.image.inst_bytes
    }
    pub fn state_values(&self) -> &[f64] {
        &self.image.state_values
    }
    pub fn prev_solve(&self) -> &[f64] {
        &self.image.prev_solve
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

#[derive(Clone, Copy, PartialEq)]
enum EvalMode {
    Full,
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
            Self::Full => flags | JACOBIANS | CALC_OP,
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

#[derive(Clone, Copy)]
struct Buffer {
    off: usize,
    len: usize,
}
struct Layout {
    inst: usize,
    v: Buffer,
    prev_solve: Buffer,
    state: Buffer,
    next: Buffer,
    residual: [Buffer; 2],
    lim: [Buffer; 2],
    jac: [Buffer; 2],
}

// Keep the owning Box in raw form so moving an arena never reborrows the
// allocation through a unique Box. Drop reconstructs it exactly once.
struct Allocation {
    words: NonNull<[MaybeUninit<u128>]>,
}
impl Drop for Allocation {
    fn drop(&mut self) {
        unsafe { drop(Box::from_raw(self.words.as_ptr())) }
    }
}
// Instance layouts are disjoint. Model storage is writable during private setup
// and read-only after publication. The final owner performs deallocation.
unsafe impl Send for Allocation {}
unsafe impl Sync for Allocation {}

struct Storage(Arc<Allocation>);
impl Storage {
    fn ptr<T>(&self, off: usize) -> *mut T {
        self.0.words.cast::<u8>().as_ptr().wrapping_add(off).cast()
    }
    fn values(&self, b: Buffer) -> &[f64] {
        unsafe { std::slice::from_raw_parts(self.ptr(b.off), b.len) }
    }
    // Layout::plan places each group of additive loader targets back to
    // back, with only alignment padding between them.
    fn clear_group(&mut self, first: Buffer, last: Buffer) {
        let bytes = last.off + last.len * size_of::<f64>() - first.off;
        // SAFETY: both endpoints belong to this arena's output scratch.
        unsafe { self.ptr::<u8>(first.off).write_bytes(0, bytes) }
    }
    fn copy(&mut self, a: Buffer, b: Buffer) {
        debug_assert_eq!(a.len, b.len);
        unsafe { ptr::copy_nonoverlapping(self.ptr::<f64>(a.off), self.ptr(b.off), a.len) }
    }
}

impl Layout {
    fn plan(m: &Model, bytes: &mut usize) -> Result<Self> {
        const { assert!(align_of::<u128>() >= 16) };
        let mut reserve = |n: usize| -> Result<usize> {
            let start = bytes
                .checked_next_multiple_of(16)
                .ok_or_else(|| invalid("arena alignment overflow"))?;
            *bytes = start
                .checked_add(n)
                .filter(|&b| b <= isize::MAX as usize)
                .ok_or_else(|| invalid("arena size overflow"))?;
            Ok(start)
        };
        let inst = reserve(m.inst_bytes.max(1))?;
        let mut buf = |len: usize| -> Result<Buffer> {
            let off = reserve(
                len.checked_mul(8)
                    .ok_or_else(|| invalid("buffer size overflow"))?,
            )?;
            Ok(Buffer { off, len })
        };
        let nodes = m.nodes.len() + 1; // extra addressable slot for ground
        Ok(Self {
            inst,
            v: buf(nodes)?,
            prev_solve: buf(nodes)?,
            state: buf(m.states)?,
            next: buf(m.states)?,
            residual: [buf(nodes)?, buf(nodes)?],
            lim: [buf(nodes)?, buf(nodes)?],
            jac: [buf(m.jac.len())?, buf(m.jac.len())?],
        })
    }
}
impl Allocation {
    fn new(bytes: usize) -> Result<Arc<Self>> {
        let mut words = Vec::new();
        words
            .try_reserve_exact(bytes.div_ceil(16))
            .map_err(|e| OsdiError::LayoutMismatch(e.to_string()))?;
        words.resize(bytes.div_ceil(16), MaybeUninit::new(0u128));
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
    String(CString),
}

/// Fixed-address native model data and the strings referenced by its parameter slots.
pub struct OsdiModel {
    setup_conditions: Option<(u64, u64)>,
    param_hash: std::sync::OnceLock<u64>,
    storage: Storage,
    settings: Vec<Setting>,
}

impl OsdiModel {
    fn blank(bytes: usize) -> Result<Arc<Self>> {
        Ok(Arc::new(Self {
            storage: Storage(Allocation::new(bytes.max(1))?),
            param_hash: Default::default(),
            setup_conditions: None,
            settings: Vec::new(),
        }))
    }
    /// Aligned native model blob size. Count once across arenas sharing this model.
    pub fn storage_bytes(&self) -> usize {
        self.storage.0.words.len() * size_of::<u128>()
    }
}

#[derive(Hash, Eq, PartialEq)]
pub(crate) struct ModelKey {
    descriptor: usize,
    gmin: u64,
    tnom: u64,
    settings: Vec<(u32, Value)>,
}

pub(crate) type ModelCache = HashMap<ModelKey, Weak<OsdiModel>>;

/// Configure model defaults and instance overrides before native setup.
pub struct InstanceBuilder(OsdiArena);

/// Immutable model and layout of a configured instance, for building private
/// workers. Native setup still runs for every instance and may change its layout.
#[derive(Clone)]
pub struct InstanceTemplate {
    library: Arc<OsdiLibrary>,
    descriptor: usize,
    model: Arc<OsdiModel>,
    scatter: Arc<ScatterMap>,
    numeric_ranges: Arc<[std::ops::Range<usize>]>,
}

impl InstanceTemplate {
    /// Allocate a fresh instance without replaying immutable model parameters.
    pub fn instance(&self) -> Result<InstanceBuilder> {
        let mut bytes = 0;
        let layout = Layout::plan(&self.library.models[self.descriptor], &mut bytes)?;
        Ok(self.builder(layout, Allocation::new(bytes)?))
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
        let mut bytes = 0;
        let mut layouts = Vec::new();
        layouts
            .try_reserve_exact(templates.size_hint().0)
            .map_err(|e| OsdiError::LayoutMismatch(e.to_string()))?;
        for t in templates {
            let layout = Layout::plan(&t.library.models[t.descriptor], &mut bytes)?;
            layouts.push((t, layout));
        }
        let memory = Allocation::new(bytes)?;
        Ok(layouts
            .into_iter()
            .map(move |(t, l)| t.builder(l, memory.clone())))
    }

    fn builder(&self, layout: Layout, memory: Arc<Allocation>) -> InstanceBuilder {
        let mut b = InstanceBuilder::new(
            &self.library,
            self.descriptor,
            layout,
            memory,
            self.model.clone(),
            self.scatter.clone(),
        );
        if b.0.model().strings.is_empty() {
            b.0.numeric_ranges = self.numeric_ranges.clone();
        }
        b
    }
}

/// Fixed-address storage for one configured instance. Every native pointer target
/// belongs to its instance storage, shared model, retained strings, or loaded library.
pub struct OsdiArena {
    configured_model: Arc<OsdiModel>,
    storage: Storage,
    layout: Layout,
    id: usize,
    tran_residuals: EvalMode,
    combine_psp: bool,
    combined: bool,
    chord: Option<(f64, f64, f64)>,
    junctions: Option<Box<bsim4::Junctions>>,
    // A cache hit uses private witness buffers. Allocate a snapshot identity
    // only when an image can actually escape this arena.
    owner: std::cell::OnceCell<Arc<()>>,
    epoch: u64,
    last_issued_epoch: u64,
    string_fixups: Vec<(usize, *mut c_char)>,
    numeric_ranges: Arc<[std::ops::Range<usize>]>,
    settings: Vec<Setting>,
    temperature: f64,
    scatter: Arc<ScatterMap>,
    report: Option<PurityReport>,
    tnom: f64,
    gmin: f64,
    lib: Arc<OsdiLibrary>,
}

// Moving the owner leaves its backing allocation and CStrings fixed. The native
// contract permits thread migration. Raw pointers prevent Sync and all calls
// (including access) require exclusive mutable access.
unsafe impl Send for OsdiArena {}

fn with_paras<T>(gmin: f64, tnom: f64, f: impl FnOnce(&mut OsdiSimParas) -> T) -> T {
    let mut names = [
        c"gmin".as_ptr().cast_mut(),
        c"tnom".as_ptr().cast_mut(),
        ptr::null_mut(),
    ];
    // Verilog-A $simparam("tnom") is specified in degrees Celsius.
    let mut vals = [gmin, tnom - 273.15];
    let mut empty = [ptr::null_mut()];
    f(&mut OsdiSimParas {
        names: names.as_mut_ptr(),
        vals: vals.as_mut_ptr(),
        names_str: empty.as_mut_ptr(),
        vals_str: ptr::null_mut(),
    })
}

fn setup_status(stage: &'static str, call: impl FnOnce(&mut OsdiInitInfo)) -> Result<()> {
    let mut info = OsdiInitInfo {
        flags: 0,
        num_errors: 0,
        errors: ptr::null_mut(),
    };
    call(&mut info);
    let reports = unsafe {
        let errors = crate::library::array(info.errors, info.num_errors, "setup errors");
        let reports = errors.map(|items| {
            items
                .iter()
                .map(|e| OsdiInitErrorReport {
                    code: e.code,
                    parameter_id: match e.code {
                        INIT_ERR_OUT_OF_BOUNDS => Some(e.payload.parameter_id),
                        _ => None,
                    },
                })
                .collect::<Vec<_>>()
        });
        unsafe extern "C" {
            fn free(p: Data);
        }
        free(info.errors.cast());
        reports?
    };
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
    pub(crate) fn allocate(lib: &Arc<OsdiLibrary>, ids: &[usize]) -> Result<Vec<Self>> {
        let mut bytes = 0;
        let layouts = ids
            .iter()
            .map(|&id| Layout::plan(&lib.models[id], &mut bytes))
            .collect::<Result<Vec<_>>>()?;
        let memory = Allocation::new(bytes)?;
        let mut blanks = HashMap::new();
        ids.iter()
            .zip(layouts)
            .map(|(&id, layout)| {
                let blank = match blanks.entry(id) {
                    std::collections::hash_map::Entry::Occupied(e) => e.into_mut(),
                    std::collections::hash_map::Entry::Vacant(e) => {
                        e.insert(OsdiModel::blank(lib.models[id].model_bytes)?)
                    }
                };
                Ok(Self::new(
                    lib,
                    id,
                    layout,
                    memory.clone(),
                    blank.clone(),
                    Default::default(),
                ))
            })
            .collect()
    }

    fn new(
        lib: &Arc<OsdiLibrary>,
        id: usize,
        layout: Layout,
        memory: Arc<Allocation>,
        model: Arc<OsdiModel>,
        scatter: Arc<ScatterMap>,
    ) -> Self {
        // Some OpenVAF implicit equations use the Jacobian request bits to
        // select their dynamic branch. PSP103VA and the Berkeley BSIM4 adapter have
        // explicit charge contributions and need neither bit for F or Q.
        // Resolve this once per arena, including on the qualification path.
        let descriptor = &lib.models[id].name;
        let tran_residuals = if lib.is_pinned_psp103(descriptor) || lib.explicit_residuals {
            EvalMode::Residuals
        } else {
            EvalMode::DynamicResiduals
        };
        Self(OsdiArena {
            configured_model: model,
            storage: Storage(memory),
            layout,
            id,
            tran_residuals,
            combine_psp: lib.is_pinned_psp103(descriptor),
            combined: false,
            chord: None,
            junctions: None,
            owner: Default::default(),
            epoch: 0,
            last_issued_epoch: 0,
            string_fixups: vec![],
            numeric_ranges: Default::default(),
            settings: vec![],
            temperature: 300.15,
            scatter,
            report: None,
            tnom: 300.15,
            gmin: 1e-12,
            lib: lib.clone(),
        })
    }
    pub fn node_names(&self) -> &[String] {
        self.0.node_names()
    }
    pub fn num_terminals(&self) -> usize {
        self.0.model().terminals
    }
    pub fn set_param_numeric(&mut self, scope: ParamScope, name: &str, value: f64) -> Result<()> {
        let param = self.0.scalar_parameter(scope, name)?;
        let value = if param.flags & PARA_TY_MASK != PARA_TY_INT {
            value
        } else if scope == ParamScope::Model
            && name.eq_ignore_ascii_case("level")
            && value == 103.6
            && matches!(
                self.0.model().name.as_str(),
                "PSP103VA" | "PSP103TVA" | "PSPNQS103VA"
            )
        {
            // SG13G2 cards use the PSP release number. The descriptor's
            // integer LEVEL denotes the model family, as in the SPICE router.
            103.
        } else {
            // Decimal scale factors can leave an integer a few ulps off.
            // Normalize before applying model-specific integer checks.
            let nearest = value.round();
            if !value.is_finite() || (value - nearest).abs() > 4. * f64::EPSILON * nearest.abs() {
                return Err(invalid(format!("expected integer for {name}, got {value}")));
            }
            nearest
        };
        let value = if self.0.is_berkeley_bsim4() {
            bsim4::numeric(name, value, param, false)?
        } else if self.0.model().name.eq_ignore_ascii_case("bsim4va") {
            bsim4::numeric(name, value, param, true)?
        } else {
            value
        };
        let value = match param.flags & PARA_TY_MASK {
            PARA_TY_REAL if value.is_finite() => Value::Real(value.to_bits()),
            PARA_TY_INT if value == f64::from(value as i32) => Value::Int(value as i32),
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
        let value = CString::new(value).map_err(|_| invalid("string contains NUL"))?;
        self.set(scope, name, Value::String(value))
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
        if setting.scope == ParamScope::Model {
            self.0.private_builder_model()?;
        }
        let p = self.0.access(setting.param, setting.scope, true)?;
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
            ParamScope::Instance => self.0.settings.push(setting),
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
        arena.report = Some(if let Some(report) = report {
            let max = arena.qualification_witness()?;
            let mut report = if arena.settings.is_empty() {
                report.clone()
            } else {
                arena.full_report()?
            };
            report.max_col_sum = report.max_col_sum.max(max);
            report.require_charge_conservation()?;
            report
        } else {
            arena.full_report()?
        });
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
        a.temperature = temperature;
        a.tnom = tnom;
        a.gmin = gmin;
        let lib = a.lib.clone();
        let m = &lib.models[a.id];
        if terminals.len() > m.terminals {
            return Err(OsdiError::InvalidNodeIndex {
                index: terminals.len(),
                count: m.terminals,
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
            let key = ModelKey {
                descriptor: a.id,
                gmin: gmin.to_bits(),
                tnom: tnom.to_bits(),
                settings: a
                    .configured_model
                    .settings
                    .iter()
                    .map(|s| (s.param.id, s.value.clone()))
                    .collect(),
            };
            let mut models = lib.configured.lock().unwrap();
            if let Some(model) = models.get(&key).and_then(Weak::upgrade) {
                a.configured_model = model;
            } else {
                a.setup_private_model(tnom, gmin)?;
                const MAX_CONFIGURED_MODELS: usize = 1024;
                if models.len() == models.capacity() || models.len() >= MAX_CONFIGURED_MODELS {
                    models.retain(|_, model| model.strong_count() > 0);
                }
                if models.len() < MAX_CONFIGURED_MODELS {
                    models.insert(key, Arc::downgrade(&a.configured_model));
                }
            }
        }
        let (inst, model) = a.data();
        let map = a.storage.ptr::<u32>(a.layout.inst + m.mapping as usize);
        unsafe {
            for i in 0..m.nodes.len() {
                map.add(i).write(i as u32)
            }
            with_paras(gmin, tnom, |paras| {
                setup_status("instance", |out| {
                    (m.setup_instance)(
                        ptr::null_mut(),
                        inst,
                        model,
                        temperature,
                        terminals.len() as u32,
                        paras,
                        out,
                    )
                })
            })?;
            let collapsed = if m.pairs.is_empty() {
                &[]
            } else {
                std::slice::from_raw_parts(
                    a.storage.ptr(a.layout.inst + m.collapsed as usize),
                    m.pairs.len(),
                )
            };
            // A replayed recipe can reuse its immutable scatter only after
            // setup has made the same collapse requests with the same wiring.
            if a.scatter.node_mapping.is_empty()
                || a.scatter.terminals != terminals
                || a.scatter.first_internal != first_internal
                || a.scatter.collapse_bits != collapsed
            {
                a.scatter = Arc::new(ScatterMap::build(m, terminals, first_internal, collapsed)?);
            }
            a.bind_nodes();
            for i in 0..m.states {
                a.storage
                    .ptr::<u32>(a.layout.inst + m.state_idx as usize)
                    .add(i)
                    .write(i as u32)
            }
        }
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
            a.string_fixups.push((a.layout.inst + off, unsafe {
                slot.cast::<*mut c_char>().read()
            }));
        }
        if !a.stateless_instance() && a.numeric_ranges.is_empty() {
            a.numeric_ranges = a.snapshot_ranges()?;
        }
        a.rebind();
        a.prepare_bsim4()?;
        Ok(a)
    }
}

impl OsdiArena {
    fn bind_nodes(&mut self) {
        let map = self
            .storage
            .ptr::<u32>(self.layout.inst + self.model().mapping as usize);
        // The validated mapping has one entry per descriptor node. The extra
        // voltage slot following the compact rows always reads zero.
        for (i, &v) in self.scatter.node_mapping.iter().enumerate() {
            unsafe {
                map.add(i).write(if v == GROUND {
                    self.active_nodes() as u32
                } else {
                    v
                })
            }
        }
    }

    fn setup_private_model(&mut self, tnom: f64, gmin: f64) -> Result<()> {
        self.private_builder_model()?;
        let model = self.configured_model.storage.ptr(0);
        with_paras(gmin, tnom, |paras| {
            setup_status("model", |out| unsafe {
                (self.model().setup_model)(ptr::null_mut(), model, paras, out)
            })
        })?;
        Arc::get_mut(&mut self.configured_model)
            .expect("private model")
            .setup_conditions = Some((tnom.to_bits(), gmin.to_bits()));
        Ok(())
    }

    fn full_report(&mut self) -> Result<PurityReport> {
        self.qualify()?;
        PurityReport::probe(self, 1e-9)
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
            descriptor: self.id,
            model: self.configured_model.clone(),
            scatter: self.scatter.clone(),
            numeric_ranges: self.numeric_ranges.clone(),
        }
    }

    /// Immutable model shared by instances of the same configured card.
    pub fn configured_model(&self) -> &Arc<OsdiModel> {
        &self.configured_model
    }
    fn model(&self) -> &Model {
        &self.lib.models[self.id]
    }
    fn data(&self) -> (Data, Data) {
        (
            self.storage.ptr(self.layout.inst),
            self.configured_model.storage.ptr(0),
        )
    }
    pub fn reactive_entries(&self) -> impl Iterator<Item = bool> + '_ {
        self.model().jac.iter().map(|j| j.react_ptr_off != u32::MAX)
    }
    /// Descriptor rows with a reactive residual, including charge that depends only on time.
    pub fn reactive_residuals(&self) -> impl Iterator<Item = bool> + '_ {
        self.model()
            .charge_offsets
            .iter()
            .map(|&off| off != u32::MAX)
    }
    /// A reactive Jacobian describes bias dependence, not independence
    /// from absolute time. Only the pinned PSP103 equations establish the
    /// latter for a device with charge. Finite purity probes cannot.
    pub fn charge_may_depend_on_time(&self) -> bool {
        !self.lib.is_pinned_psp103(&self.model().name)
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
            && self.temperature.to_bits() == other.temperature.to_bits()
            && self.scatter.terminals == other.scatter.terminals
            && self.scatter.node_mapping == other.scatter.node_mapping
            && self.scatter.collapse_bits == other.scatter.collapse_bits
            && self
                .settings
                .iter()
                .map(|s| (s.param.id, &s.value))
                .eq(other.settings.iter().map(|s| (s.param.id, &s.value)))
    }
    pub fn active_nodes(&self) -> usize {
        self.scatter.local_to_external.len()
    }
    pub(crate) fn state_values(&self) -> &[f64] {
        self.storage.values(self.layout.state)
    }
    pub(crate) fn restore_state_values(&mut self, values: &[f64]) {
        let state = self.layout.state;
        // The state buffer is disjoint from the native instance and owned by this arena.
        unsafe { std::slice::from_raw_parts_mut(self.storage.ptr(state.off), state.len) }
            .copy_from_slice(values);
    }
    pub fn num_states(&self) -> usize {
        self.model().states
    }
    /// Whether rollback needs only OSDI state and voltages. Native outputs
    /// are then scratch, valid until the next evaluation. The Berkeley shim
    /// rejects nonzero trnqsMod and acnqsMod before publishing an instance.
    pub fn stateless_instance(&self) -> bool {
        self.lib.stateless_instance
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
        self.report.as_mut().expect("setup completed").gauge_slots = shifted
            .iter()
            .enumerate()
            .filter_map(|(i, &shift)| shift.then_some(i))
            .collect();
        Ok(())
    }
    pub fn purity_report(&self) -> &PurityReport {
        self.report.as_ref().expect("setup completed")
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
        let slot = unsafe { (self.model().access)(inst, model, p.id, flags) };
        let aligned = match p.flags & PARA_TY_MASK {
            PARA_TY_REAL => slot.cast::<f64>().is_aligned(),
            PARA_TY_INT => slot.cast::<i32>().is_aligned(),
            _ => slot.cast::<Data>().is_aligned(),
        };
        if slot.is_null() || !aligned {
            return Err(invalid(format!("invalid access slot for id {}", p.id)));
        }
        if set {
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
        let params = &self.model().params;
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
        let &p = params
            .get(name)
            .or_else(|| params.get(&name.to_ascii_lowercase()))
            .ok_or_else(|| OsdiError::UnknownParam(name.into()))?;
        let kind = p.flags & PARA_KIND_MASK;
        if kind == PARA_KIND_OPVAR
            || (kind == PARA_KIND_MODEL && scope == ParamScope::Instance)
            || p.len != 0
        {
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
        Ok(unsafe {
            self.read_param(scope, name, PARA_TY_REAL)?
                .cast::<f64>()
                .read()
        })
    }
    pub fn get_int_param(&mut self, scope: ParamScope, name: &str) -> Result<i32> {
        Ok(unsafe {
            self.read_param(scope, name, PARA_TY_INT)?
                .cast::<i32>()
                .read()
        })
    }
    pub fn get_string_param(&mut self, scope: ParamScope, name: &str) -> Result<String> {
        let s = unsafe {
            self.read_param(scope, name, PARA_TY_STR)?
                .cast::<*const c_char>()
                .read()
        };
        if s.is_null() {
            return Err(invalid("unset string"));
        }
        Ok(unsafe { CStr::from_ptr(s) }.to_string_lossy().into_owned())
    }
    /// Read a scalar real or integer output of the most recent CALC_OP evaluation.
    /// For bsim4va without native outputs, sample the quasi-static terminal
    /// quantities at the last evaluated voltages. See [Self::dc_opvars].
    pub fn get_opvar(&mut self, name: &str) -> Result<f64> {
        if self.epoch != 0 && self.bsim4_without_outputs() {
            let v = self.storage.values(self.layout.prev_solve)[..self.active_nodes()].to_vec();
            return self.bsim4_opvars(&v, [name])?[0]
                .ok_or_else(|| OsdiError::UnknownParam(name.into()));
        }
        let p = *self
            .model()
            .params
            .get(&name.to_ascii_lowercase())
            .ok_or_else(|| OsdiError::UnknownParam(name.into()))?;
        if p.flags & PARA_KIND_MASK != PARA_KIND_OPVAR || p.len != 0 {
            return Err(OsdiError::UnsupportedFeature(format!(
                "expected scalar opvar {name}"
            )));
        }
        let slot = self.access(p, ParamScope::Instance, false)?;
        match p.flags & PARA_TY_MASK {
            PARA_TY_REAL => Ok(unsafe { slot.cast::<f64>().read() }),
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
        if self.bsim4_without_outputs() {
            return self.bsim4_opvars(v, names);
        }
        let image = self.snapshot();
        let result = (|| {
            self.eval(v, 0., ANALYSIS_DC | ANALYSIS_STATIC)?;
            let mut values = [None; N];
            for (dst, name) in values.iter_mut().zip(names) {
                if self
                    .model()
                    .params
                    .get(&name.to_ascii_lowercase())
                    .is_some_and(|p| p.flags & PARA_KIND_MASK == PARA_KIND_OPVAR)
                {
                    let value = self.get_opvar(name)?;
                    if !value.is_finite() {
                        return Err(invalid(format!("non-finite opvar {name}")));
                    }
                    *dst = Some(value);
                }
            }
            Ok(values)
        })();
        self.restore(&image)?;
        result
    }

    fn snapshot_ranges(&self) -> Result<Arc<[std::ops::Range<usize>]>> {
        let mut ranges = Vec::new();
        let mut holes: Vec<_> = self
            .jacobian_pointers()
            .map(|(offset, _)| offset)
            .chain(self.string_fixups.iter().map(|p| p.0))
            .collect();
        holes.sort_unstable();
        let mut start = 0;
        for hole in holes {
            let offset = hole - self.layout.inst;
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
        Ok(ranges.into())
    }
    // The descriptor supplies the offsets. Only their targets are arena-local.
    fn jacobian_pointers(&self) -> impl Iterator<Item = (usize, *mut f64)> + '_ {
        let m = self.model();
        let l = &self.layout;
        let resist = (0..m.jac.len()).map(move |i| {
            (
                l.inst + m.resist as usize + i * size_of::<Data>(),
                self.storage.ptr(l.jac[0].off + i * 8),
            )
        });
        let react = m
            .jac
            .iter()
            .enumerate()
            .filter(|(_, j)| j.react_ptr_off != u32::MAX)
            .map(move |(i, j)| {
                (
                    l.inst + j.react_ptr_off as usize,
                    self.storage
                        .ptr(l.jac[usize::from(!self.combined)].off + i * 8),
                )
            });
        resist.chain(react)
    }

    fn rebind(&mut self) {
        self.jacobian_pointers()
            .for_each(|(off, p)| unsafe { self.storage.ptr::<*mut f64>(off).write(p) });
        for &(off, p) in &self.string_fixups {
            unsafe { self.storage.ptr::<*mut c_char>(off).write(p) }
        }
    }
    pub fn snapshot(&self) -> OsdiStateSnapshot {
        let mut image = StateImage::default();
        self.capture(&mut image);
        OsdiStateSnapshot {
            owner: self.owner.get_or_init(Default::default).clone(),
            image: Arc::new(image),
        }
    }

    /// Capture history for replay with a caller-supplied bias. For stateless
    /// instances the next evaluation overwrites the voltage scratch and
    /// restore invalidates the chord. Other models need the full image.
    pub fn snapshot_states(&self) -> OsdiStateSnapshot {
        let mut image = StateImage::default();
        self.capture_states(&mut image);
        OsdiStateSnapshot {
            owner: self.owner.get_or_init(Default::default).clone(),
            image: Arc::new(image),
        }
    }

    /// Refresh a replay image, reusing its buffers when no clone holds them.
    pub fn snapshot_states_into(&self, dest: &mut OsdiStateSnapshot) {
        if self.owns(dest)
            && let Some(image) = Arc::get_mut(&mut dest.image)
        {
            self.capture_states(image);
        } else {
            *dest = self.snapshot_states();
        }
    }

    fn capture_states(&self, image: &mut StateImage) {
        if self.stateless_instance() {
            image.epoch = self.epoch;
            image.state_values.clear();
            image.state_values.extend_from_slice(self.state_values());
            image.prev_solve.clear();
            image.inst_bytes.clear();
        } else {
            self.capture(image);
        }
    }

    fn capture(&self, image: &mut StateImage) {
        image.epoch = self.epoch;
        image.state_values.clear();
        image.state_values.extend_from_slice(self.state_values());
        let mut solve = self.storage.values(self.layout.prev_solve);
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
        for r in self.numeric_ranges.iter() {
            unsafe {
                ptr::copy_nonoverlapping(
                    self.storage.ptr(self.layout.inst + r.start),
                    bytes.as_mut_ptr().add(r.start),
                    r.len(),
                )
            }
        }
    }
    fn owns(&self, image: &OsdiStateSnapshot) -> bool {
        self.owner
            .get()
            .is_some_and(|id| Arc::ptr_eq(id, &image.owner))
    }
    pub fn restore(&mut self, image: &OsdiStateSnapshot) -> Result<()> {
        if !self.owns(image) {
            return Err(OsdiError::LayoutMismatch(
                "snapshot belongs to another arena".into(),
            ));
        }
        self.restore_image(&image.image);
        Ok(())
    }

    // Both callers use an image captured from this arena.
    fn restore_image(&mut self, image: &StateImage) {
        self.chord = None;
        // A state-only restore can leave voltage scratch from another bias
        // at this epoch. A subsequent full restore still has to replace it.
        if self.epoch == image.epoch && (!self.stateless_instance() || image.prev_solve.is_empty())
        {
            return;
        }
        if !image.inst_bytes.is_empty() {
            unsafe {
                ptr::copy_nonoverlapping(
                    image.inst_bytes.as_ptr(),
                    self.storage.ptr(self.layout.inst),
                    image.inst_bytes.len(),
                );
            }
            self.rebind();
        }
        unsafe {
            ptr::copy_nonoverlapping(
                image.prev_solve.as_ptr(),
                self.storage.ptr(self.layout.prev_solve.off),
                image.prev_solve.len(),
            );
        }
        self.restore_state_values(&image.state_values);
        self.epoch = image.epoch;
    }

    fn load_native_densities(
        &self,
        hz: f64,
        psd: &mut [f64],
        log_density: &mut Vec<f64>,
    ) -> Result<()> {
        let desc = self.model();
        psd.fill(f64::NAN);
        let (inst, model) = self.data();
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

    fn load_densities(&self, hz: f64, psd: &mut [f64], log_density: &mut Vec<f64>) -> Result<()> {
        self.load_native_densities(hz, psd, log_density)?;
        for (source, p) in psd.iter().enumerate() {
            if !p.is_finite() || *p < 0. {
                return Err(invalid(format!(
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

    /// Record a frequency grid at one DC operating point. Native pointers and
    /// mutable arena state never escape into the tape or its frequency workers.
    pub fn noise_tape<'g>(
        &mut self,
        bias: &[f64],
        grid: &'g [f64],
    ) -> Result<crate::NoiseTape<'g>> {
        if grid.iter().any(|hz| !hz.is_finite() || *hz <= 0.) {
            return Err(invalid("noise frequency must be finite and positive"));
        }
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
        if !grid.is_empty() {
            let image = self.snapshot();
            let result = (|| {
                self.eval(bias, 0., ANALYSIS_NOISE | CALC_NOISE)?;
                drain_gate = self.drain_gate()?;
                if !sources.is_empty() {
                    let mut log_density = Vec::new();
                    for (&hz, block) in grid.iter().zip(densities.chunks_exact_mut(sources.len())) {
                        self.load_densities(hz, block, &mut log_density)?;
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
            && self.lib.is_pinned_psp103(&self.model().name)
            && matches!(self.get_int_param(ParamScope::Model, "swgeo"), Ok(1))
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
        self.sample_noise(v, time, false)
    }

    /// Frequency-domain adjoints already include internal flow equations.
    pub fn periodic_noise(&mut self, v: &[f64], time: f64) -> Result<crate::WhiteNoiseSample> {
        self.sample_noise(v, time, true)
    }

    fn sample_noise(
        &mut self,
        v: &[f64],
        time: f64,
        spectral: bool,
    ) -> Result<crate::WhiteNoiseSample> {
        let desc = self.model();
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
            self.eval(v, time, ANALYSIS_NOISE | CALC_NOISE)?;
            let mut logs = Vec::new();
            self.load_densities(1., &mut density, &mut logs)?;
            // A sampled PSD cannot establish that a colored spectrum vanishes
            // between samples. Typed flicker has the law power / Hz^exponent.
            let desc = self.model();
            let params = desc.load_noise_params.map(|load| {
                let mut power = vec![f64::NAN; density.len()];
                let mut exponent = vec![f64::NAN; density.len()];
                let (inst, model) = self.data();
                // SAFETY: both outputs have one entry per descriptor source.
                unsafe { load(inst, model, power.as_mut_ptr(), exponent.as_mut_ptr()) };
                (power, exponent)
            });
            let mut sample = crate::WhiteNoiseSample::from_density(
                desc,
                &self.scatter,
                (!spectral).then(|| self.storage.values(self.layout.jac[0])),
                &density,
                params.as_ref().map(|(p, e)| (p.as_slice(), e.as_slice())),
            )?;
            if let Some((_, exponents)) = params {
                sample.bsim4_channel = self.bsim4_channel_noise(&density, &exponents)?;
            }
            sample.drain_gate = self.drain_gate()?;
            if !spectral && sample.drain_gate.is_some() {
                return Err(OsdiError::UnsupportedFeature(
                    "TNOIMOD=2 requires signed frequency projection".into(),
                ));
            }
            Ok(sample)
        })();
        self.restore(&image)?;
        sample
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
    /// by the solver. Residual-only calls skip both Jacobian loaders. Transient
    /// calls also omit native derivative requests when the model's equations
    /// are known to be independent of those flags.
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

    /// Evaluate a DAE stamp directly from the solver vector. The binding
    /// lists one global index per active local node, in compact node order.
    pub fn eval_dae_mapped(
        &mut self,
        x: &[f64],
        rows: &[usize],
        time: f64,
        flags: u32,
        gmin: f64,
        load_jacobians: bool,
    ) -> Result<InstanceEvalOutput<'_>> {
        if rows.len() != self.active_nodes() {
            return Err(OsdiError::LayoutMismatch(
                "wrong voltage binding size".into(),
            ));
        }
        let v = self.layout.v;
        // SAFETY: v is this instance's exclusive input scratch, with space
        // for all active nodes and the ground sentinel.
        let solve = unsafe { std::slice::from_raw_parts_mut(self.storage.ptr(v.off), v.len) };
        for (dst, &i) in solve.iter_mut().zip(rows) {
            *dst = *x.get(i).ok_or_else(|| invalid("invalid voltage binding"))?;
        }
        self.eval_prepared(time, flags, gmin, self.dae_mode(flags, load_jacobians))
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
        // A local chord is valid only inside this Newton stage. The solver
        // always checks the true unlimited residual before accepting a step.
        if self.chord == Some((time, gmin, k))
            && flags == ANALYSIS_TRAN | ENABLE_LIM
            && v.len() == self.active_nodes()
        {
            let l = &self.layout;
            let old = self.storage.values(l.prev_solve);
            if v.iter().zip(old).all(|(a, b)| (a - b).abs() <= 1e-9) {
                let jr = self.storage.values(l.jac[0]);
                // Equivalent limiter correction J*(v_anchor - v), including kQ.
                // SAFETY: the limiter buffer is disjoint from the read-only stamp.
                let rhs = unsafe {
                    std::slice::from_raw_parts_mut(self.storage.ptr::<f64>(l.lim[0].off), v.len())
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
        let mode = if self.combine_psp {
            EvalMode::Combined(k)
        } else {
            EvalMode::Newton
        };
        self.eval_mode(v, time, flags, gmin, mode)
    }

    fn dae_mode(&self, flags: u32, load_jacobians: bool) -> EvalMode {
        match (flags & ANALYSIS_STATIC != 0, load_jacobians) {
            (true, true) => EvalMode::StaticNewton,
            (false, true) => EvalMode::Newton,
            (true, false) => EvalMode::Residuals,
            (false, false) if flags & ANALYSIS_TRAN != 0 => self.tran_residuals,
            (false, false) => EvalMode::DynamicResiduals,
        }
    }

    /// Evaluate only the residuals and, when limiting is enabled, the limiter RHS.
    /// Skips Jacobian loads and returns empty `jr` and `jq` slices.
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
        let n = self.active_nodes();
        if v.len() != n {
            return Err(OsdiError::LayoutMismatch(format!(
                "expected {n} voltages, received {}",
                v.len()
            )));
        }
        // SAFETY: the active node count was checked above.
        unsafe { ptr::copy_nonoverlapping(v.as_ptr(), self.storage.ptr(self.layout.v.off), n) };
        self.eval_prepared(abstime, flags, gmin, mode)
    }

    fn eval_prepared(
        &mut self,
        abstime: f64,
        flags: u32,
        gmin: f64,
        mode: EvalMode,
    ) -> Result<InstanceEvalOutput<'_>> {
        let n = self.active_nodes();
        let (inst, model) = self.data();
        let l = &mut self.layout;
        let m = &self.lib.models[self.id];
        self.chord = None;
        // A failed callback can still modify a stateful instance. Its entry
        // snapshot must not be skipped when the caller rolls back.
        self.last_issued_epoch = self
            .last_issued_epoch
            .checked_add(1)
            .ok_or_else(|| invalid("arena epoch exhausted"))?;
        self.epoch = self.last_issued_epoch;
        let flags = mode.native_flags(flags);
        if l.state.len != 0 {
            self.storage.copy(l.state, l.next);
        }
        let bound_step;
        let ret;
        unsafe {
            let solve = self.storage.ptr::<f64>(l.v.off);
            // Collapsed nodes and the ground sentinel must still read zero.
            solve.add(n).write_bytes(0, l.v.len - n);
            ret = with_paras(gmin, self.tnom, |paras| {
                let mut info = OsdiSimInfo {
                    paras: *paras,
                    abstime,
                    prev_solve: self.storage.ptr(l.v.off),
                    prev_state: self.storage.ptr(l.state.off),
                    next_state: self.storage.ptr(l.next.off),
                    flags,
                };
                (m.eval)(ptr::null_mut(), inst, model, &mut info)
            });
            if ret & (EVAL_RET_FLAG_FATAL | EVAL_RET_FLAG_FINISH | EVAL_RET_FLAG_STOP) != 0 {
                return Err(OsdiError::EvalFailed { flags: ret });
            }
            bound_step = if m.bound != u32::MAX {
                let dt = self.storage.ptr::<f64>(l.inst + m.bound as usize).read();
                if dt.is_nan() || dt <= 0.0 {
                    return Err(invalid("nonpositive or NaN bound_step"));
                }
                dt.is_finite().then_some(dt)
            } else {
                None
            };
        }
        std::mem::swap(&mut l.v, &mut l.prev_solve);
        self.load_stamp(flags, mode);
        let l = &mut self.layout;
        // Commit only successful evaluations. The old state is scratch
        // now and will be seeded from the committed state on the next call.
        std::mem::swap(&mut l.state, &mut l.next);
        if let EvalMode::Combined(k) = mode
            && l.state.len == 0
            && flags == mode.native_flags(ANALYSIS_TRAN | ENABLE_LIM)
            && ret == 0
            && bound_step.is_none()
            && self
                .report
                .as_ref()
                .is_some_and(|r| r.purity == crate::Purity::Pure)
        {
            self.chord = Some((abstime, gmin, k));
        }
        let (jr, jq) = if mode.residual_only() {
            (&[][..], &[][..])
        } else if self.combined {
            (self.storage.values(l.jac[0]), &[][..])
        } else {
            (self.storage.values(l.jac[0]), self.storage.values(l.jac[1]))
        };
        Ok(InstanceEvalOutput {
            scatter: &self.scatter,
            f: &self.storage.values(l.residual[0])[..n],
            q: &self.storage.values(l.residual[1])[..n],
            jr,
            jq,
            lim_rhs_resist: &self.storage.values(l.lim[0])[..n],
            lim_rhs_react: &self.storage.values(l.lim[1])[..n],
            limited: ret & EVAL_RET_FLAG_LIM != 0,
            bound_step,
        })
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
        let l = &self.layout;
        let m = &self.lib.models[self.id];
        self.storage.clear_group(l.residual[0], l.lim[1]);
        unsafe {
            for j in 0..2 {
                (m.residual[j])(inst, model, self.storage.ptr(l.residual[j].off));
                if flags & ENABLE_LIM != 0
                    && let Some(load) = m.limit[j]
                {
                    load(inst, model, self.storage.ptr(l.lim[j].off))
                }
            }
            if !mode.residual_only() {
                self.storage
                    .clear_group(l.jac[0], l.jac[usize::from(!self.combined)]);
                (m.jr)(inst, model);
                if let EvalMode::Combined(k) = mode {
                    (m.jq)(inst, model, k);
                } else if mode != EvalMode::StaticNewton {
                    (m.jq)(inst, model, 1.0);
                    if let Some(junctions) = &self.junctions {
                        let jq = std::slice::from_raw_parts_mut(
                            self.storage.ptr(l.jac[1].off),
                            l.jac[1].len,
                        );
                        junctions.stamp(&self.scatter, self.storage.values(l.prev_solve), jq);
                    }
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
                    let mut b = base.lib.instance(&base.model().name)?;
                    for input in &base.configured_model.settings {
                        b.apply(input.clone())?;
                    }
                    b
                }
            };
            for input in &base.settings {
                b.apply(input.clone())?;
            }
            b.set_real_param(scope, name, v)?;
            if scope == ParamScope::Model {
                // Keep both signs out of the library's shared model cache.
                b.0.setup_private_model(base.tnom, base.gmin)?;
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

#[cfg(test)]
#[path = "../../zams-solve/tests/support/osdi_dir.rs"]
mod osdi_dir;

#[test]
#[ignore = "requires third_party/osdi pinned PSP103 library"]
fn psp103_transient_residual_request_omits_both_jacobians() {
    let path = osdi_dir::osdi_dir().join("osdi/psp103.osdi");
    let lib = unsafe { OsdiLibrary::load(path) }.unwrap();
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
}

#[test]
#[ignore = "requires third_party/osdi"]
fn bsim4_ecl_qualification() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let dir = std::env::temp_dir().join(format!("bsim4-{}", std::process::id()));
    std::fs::create_dir(&dir)?;
    let path = dir.join("bsim4_ecl.osdi");
    let mut build = std::process::Command::new("python3");
    build
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .arg("pdk/prepare_bsim4_ecl.py")
        .arg(osdi_dir::osdi_dir());
    assert!(build.arg(&path).status()?.success());
    let library = unsafe { OsdiLibrary::load(&path)? };
    std::fs::remove_file(path)?;
    std::fs::remove_dir(dir)?;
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
            a.chord = Some((0., 1e-12, 1.));
            a.restore_image(&StateImage {
                epoch: scratch.epoch,
                ..Default::default()
            });
            assert!(a.chord.is_none());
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
    Ok(())
}
