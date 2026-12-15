use crate::abi::*;
use crate::{InstanceBuilder, OsdiError, Result, ScatterMap, SlotClass};
use libloading::Library;
#[cfg(unix)]
use libloading::os::unix::{Library as UnixLibrary, RTLD_LOCAL, RTLD_NOW};
use std::collections::HashMap;
use std::ffi::{CStr, c_char};
use std::path::Path;
use std::sync::{Arc, Mutex, OnceLock, Weak};

#[cfg(target_os = "linux")]
fn preload_libm() -> Result<()> {
    // OpenVAF-Reloaded emits no DT_NEEDED for libm. Keep its symbols available
    // globally for all subsequently loaded models.
    use libloading::os::unix::RTLD_GLOBAL;
    static LIBM: OnceLock<std::result::Result<UnixLibrary, String>> = OnceLock::new();
    LIBM.get_or_init(|| {
        unsafe { UnixLibrary::open(Some("libm.so.6"), RTLD_NOW | RTLD_GLOBAL) }
            .map_err(|e| format!("preloading libm.so.6: {e}"))
    })
    .as_ref()
    .map(|_| ())
    .map_err(|e| OsdiError::LoadFailed(e.clone()))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum AbiVersion {
    V0_3,
    V0_4,
    V0_5,
}

#[derive(Clone, Copy)]
pub(crate) struct Parameter {
    pub id: u32,
    pub flags: u32,
    pub len: u32,
}

pub(crate) struct Model {
    pub layout: crate::arena::Layout,
    pub noise_sources: Vec<(String, OsdiNodePair)>,
    pub noise_nodes: Vec<usize>,
    pub spice_rhs_dc: Option<unsafe extern "C" fn(Data, Data, *mut f64, *mut f64)>,
    pub spice_rhs_tran: Option<unsafe extern "C" fn(Data, Data, *mut f64, *mut f64, f64)>,
    pub noise: Vec<crate::noise::NoiseEntry>,
    pub load_noise04: Option<Noise04>,
    pub load_noise_params: Option<NoiseParams>,
    pub load_noise03: Option<Noise03>,
    pub electrical: Vec<bool>,
    pub charge_offsets: Vec<u32>,
    pub typed_noise: bool,
    pub uses_abstime: bool,
    pub name: String,
    pub nodes: Vec<String>,
    pub node_class: Vec<SlotClass>,
    pub terminals: usize,
    pub jac: Vec<OsdiJacobianEntry>,
    pub pairs: Vec<OsdiNodePair>,
    pub params: HashMap<String, Parameter>,
    pub strings: Vec<Parameter>,
    pub last_scatter: Mutex<Weak<ScatterMap>>,
    pub numeric_ranges: OnceLock<Vec<std::ops::Range<usize>>>,
    pub non_real_instance_params: Vec<Parameter>,
    pub collapsed: u32,
    pub mapping: u32,
    pub resist: u32,
    pub states: usize,
    pub state_idx: u32,
    pub bound: u32,
    pub inst_bytes: usize,
    pub model_bytes: usize,
    pub access: Access,
    pub setup_model: SetupModel,
    pub setup_instance: SetupInstance,
    pub eval: Eval,
    pub residual: [Load; 2],
    pub limit: [Option<Load>; 2],
    pub jr: Jacobian,
    pub jq: JacobianScaled,
}

pub struct OsdiLibrary {
    pub(crate) explicit_residuals: bool,
    pub(crate) stateless_instance: bool,
    pub(crate) time_independent_charge: bool,
    version: AbiVersion,
    file_hash: Option<u64>,
    pub(crate) models: Vec<Model>,
    pub(crate) configured: Mutex<crate::arena::ModelCache>,
    _library: Library,
}

pub(crate) fn invalid(s: impl Into<String>) -> OsdiError {
    OsdiError::InvalidDescriptor(s.into())
}

unsafe fn symbol<T>(lib: &Library, name: &'static str) -> Result<*mut T> {
    let p = unsafe { lib.get::<*mut T>(name.as_bytes()) }
        .map_err(|_| OsdiError::MissingSymbol(name))?;
    if p.is_null() || !p.is_aligned() {
        return Err(invalid(name));
    }
    Ok(*p)
}

// Native provenance and allocation lengths are part of the load contract.
// Check null, alignment and Rust slice-length constraints before borrowing.
pub(crate) unsafe fn array<'a, T>(ptr: *const T, n: u32, label: &str) -> Result<&'a [T]> {
    if n == 0 {
        return Ok(&[]);
    }
    if ptr.is_null() || !ptr.is_aligned() || n as usize > isize::MAX as usize / size_of::<T>() {
        return Err(invalid(label));
    }
    Ok(unsafe { std::slice::from_raw_parts(ptr, n as usize) })
}

pub(crate) unsafe fn name(ptr: *const c_char) -> Result<String> {
    if ptr.is_null() {
        return Err(invalid("null name"));
    }
    unsafe { CStr::from_ptr(ptr) }
        .to_str()
        .map(String::from)
        .map_err(|_| invalid("invalid UTF-8 name"))
}

unsafe fn descriptor_stride(lib: &Library, version: AbiVersion) -> Result<usize> {
    let allowed: &[usize] = match version {
        AbiVersion::V0_3 => &[size_of::<OsdiDescriptor>()],
        AbiVersion::V0_4 => &[
            size_of::<OsdiDescriptor04Official>(),
            size_of::<OsdiDescriptor04>(),
        ],
        AbiVersion::V0_5 => &[
            size_of::<OsdiDescriptor05>(),
            368,
            size_of::<OsdiDescriptor05Ext>(),
        ],
    };
    let stride = match unsafe { lib.get::<*const u32>(b"OSDI_DESCRIPTOR_SIZE") } {
        Ok(p) if !p.is_null() && p.is_aligned() => unsafe { **p as usize },
        Ok(_) => {
            return Err(OsdiError::LayoutMismatch(
                "invalid OSDI_DESCRIPTOR_SIZE".into(),
            ));
        }
        Err(_) if version == AbiVersion::V0_3 => size_of::<OsdiDescriptor>(),
        Err(_) => return Err(OsdiError::MissingSymbol("OSDI_DESCRIPTOR_SIZE")),
    };
    if !allowed.contains(&stride) {
        return Err(OsdiError::LayoutMismatch(format!(
            "{version:?} descriptor size {stride}, expected one of {allowed:?}"
        )));
    }
    Ok(stride)
}

fn check_module_flags(flags: u32) -> Result<()> {
    for (bit, feature) in [
        (MODULEFLAG_HIDDEN_STATE, "hidden_state"),
        (MODULEFLAG_INITIAL_STEP, "initial_step"),
        (MODULEFLAG_FINAL_STEP, "final_step"),
    ] {
        if flags & bit != 0 {
            return Err(OsdiError::UnsupportedFeature(feature.into()));
        }
    }
    let unknown = flags & !(MODULEFLAG_ABSTIME | MODULEFLAG_COMPACT);
    if unknown != 0 {
        return Err(OsdiError::UnsupportedFeature(format!(
            "module flags {unknown:#x}"
        )));
    }
    Ok(())
}

unsafe fn read_models(lib: &Library, version: AbiVersion, count: usize) -> Result<Vec<Model>> {
    let stride = unsafe { descriptor_stride(lib, version)? };
    // symbol rejects null. All allowed strides preserve 8-byte alignment.
    let base_ptr = unsafe { symbol::<u8>(lib, "OSDI_DESCRIPTORS")? };
    if !base_ptr.addr().is_multiple_of(8)
        || count
            .checked_mul(stride)
            .is_none_or(|n| n > isize::MAX as usize)
    {
        return Err(OsdiError::LayoutMismatch("invalid descriptor array".into()));
    }

    let mut models = Vec::new();
    for i in 0..count {
        // The DSO guarantees the array extent. Only borrow fields covered by
        // this version and stride, skipping the opaque final word at 368 bytes.
        unsafe {
            let ptr = base_ptr.add(i * stride);
            let (prefix, flags, absdelay_count) = match version {
                AbiVersion::V0_3 => {
                    let d = &*ptr.cast::<OsdiDescriptor>();
                    let mut model = Model::read(d)?;
                    model.load_noise03 = d.load_noise;
                    models.push(model);
                    continue;
                }
                AbiVersion::V0_4 if stride == size_of::<OsdiDescriptor04Official>() => {
                    let d = &*ptr.cast::<OsdiDescriptor04Official>();
                    (&d.prefix, d.flags, 0)
                }
                AbiVersion::V0_4 => {
                    let d = &*ptr.cast::<OsdiDescriptor04>();
                    // The legacy flat fields share the prefix declaration.
                    (&*ptr.cast::<OsdiDescriptor04Prefix>(), 0, d.absdelay_count)
                }
                AbiVersion::V0_5 => {
                    let d = &*ptr.cast::<OsdiDescriptor05>();
                    (&d.prefix, d.module_flags, d.absdelay_count)
                }
            };
            check_module_flags(flags)?;
            if absdelay_count != 0 {
                return Err(OsdiError::UnsupportedFeature("absdelay".into()));
            }
            if version == AbiVersion::V0_5 && stride == size_of::<OsdiDescriptor05Ext>() {
                let ext = &*ptr.cast::<OsdiDescriptor05Ext>();
                if ext.transition_count != 0 {
                    return Err(OsdiError::UnsupportedFeature("transition".into()));
                }
                if ext.discontinuity_offset != u32::MAX {
                    return Err(OsdiError::UnsupportedFeature("discontinuity".into()));
                }
            }
            let mut model = Model::read(&prefix.base)?;
            model.uses_abstime = flags & MODULEFLAG_ABSTIME != 0;
            model.read_noise(prefix)?;
            models.push(model);
        }
    }
    Ok(models)
}

impl OsdiLibrary {
    /// FNV-1a of the library file, if loaded from a readable path.
    pub fn file_hash(&self) -> Option<u64> {
        self.file_hash
    }

    /// Identify the PSP103VA descriptor in the pinned SG13G2 toolchain image.
    pub fn is_pinned_psp103(&self, descriptor: &str) -> bool {
        self.file_hash == Some(0x5b00_515a_9aa0_55ba) && descriptor.eq_ignore_ascii_case("PSP103VA")
    }

    /// Load native code, validate its metadata and qualify every default model at
    /// 300.15 K with distinct terminals. Configured instances can run full
    /// qualification or use a post-setup qualification cache.
    ///
    /// # Safety
    /// The caller trusts the DSO, including its constructors, native pointer extents,
    /// strings, callbacks and allocator ABI. Independent instances must be thread-safe
    /// and movable between threads. After `setup_model`, instance setup, reads and
    /// evaluation must support concurrent access to the same immutable model.
    /// Instance setters must only change instance data. Instance padding may be
    /// uninitialized. The instance may contain only value data except for declared Jacobian slots,
    /// immutable scalar string slots and self-relative scratch in an opted-in
    /// stateless instance. A nonzero ZAMS_OSDI_STATELESS_INSTANCE guarantees
    /// that only OSDI states carry history and private pointers are rebound
    /// after relocation. OSDI does not
    /// describe private pointers, external mutable state, or an instance destructor.
    /// Native code may not retain temporary arguments or change registered callbacks.
    pub unsafe fn load(path: impl AsRef<Path>) -> Result<Arc<Self>> {
        #[cfg(target_os = "linux")]
        preload_libm()?;
        #[cfg(unix)]
        let lib = unsafe { UnixLibrary::open(Some(path.as_ref()), RTLD_NOW | RTLD_LOCAL) }
            .map(Library::from);
        #[cfg(not(unix))]
        let lib = unsafe { Library::new(path.as_ref()) };
        let lib = lib.map_err(|e| OsdiError::LoadFailed(e.to_string()))?;
        unsafe {
            let major = *symbol::<u32>(&lib, "OSDI_VERSION_MAJOR")?;
            let minor = *symbol::<u32>(&lib, "OSDI_VERSION_MINOR")?;
            let version = match (major, minor) {
                (0, 3) => AbiVersion::V0_3,
                (0, 4) => AbiVersion::V0_4,
                (0, 5) => AbiVersion::V0_5,
                _ => return Err(OsdiError::UnsupportedVersion { major, minor }),
            };
            let count = *symbol::<u32>(&lib, "OSDI_NUM_DESCRIPTORS")?;
            if count == 0 {
                return Err(OsdiError::NullDescriptor);
            }
            let models = read_models(&lib, version, count as usize)?;
            static REGISTER: Mutex<()> = Mutex::new(());
            {
                let _lock = REGISTER.lock().unwrap_or_else(|p| p.into_inner());
                crate::limiter::register(&lib)?;
            }
            let library = Arc::new(Self {
                version,
                // Opt-in for DSOs whose F and Q are independent of Jacobian flags.
                explicit_residuals: lib.get::<Data>(b"ZAMS_OSDI_EXPLICIT_RESIDUALS").is_ok(),
                time_independent_charge: lib
                    .get::<*const u32>(b"ZAMS_OSDI_TIME_INDEPENDENT_CHARGE")
                    .is_ok_and(|p| !p.is_null() && p.is_aligned() && **p == 1),
                stateless_instance: lib
                    .get::<*const u32>(b"ZAMS_OSDI_STATELESS_INSTANCE")
                    .is_ok_and(|p| !p.is_null() && p.is_aligned() && **p != 0),
                file_hash: path
                    .as_ref()
                    .parent()
                    .filter(|p| !p.as_os_str().is_empty())
                    .and_then(|_| std::fs::read(path.as_ref()).ok())
                    .map(|bytes| {
                        bytes.iter().fold(0xcbf29ce484222325u64, |h, &b| {
                            (h ^ u64::from(b)).wrapping_mul(0x100000001b3)
                        })
                    }),
                models,
                configured: Mutex::default(),
                _library: lib,
            });
            for (id, model) in library.models.iter().enumerate() {
                let terminals: Vec<_> = (0..model.terminals as u32).collect();
                let builder = InstanceBuilder::allocate(&library, &[id])?.pop().unwrap();
                builder.setup(300.15, &terminals, terminals.len() as u32)?;
            }
            Ok(library)
        }
    }

    pub fn version(&self) -> AbiVersion {
        self.version
    }
    pub fn model_names(&self) -> impl Iterator<Item = &str> {
        self.models.iter().map(|m| m.name.as_str())
    }
    pub fn instance(self: &Arc<Self>, name: &str) -> Result<InstanceBuilder> {
        Ok(self
            .instances(&[name])?
            .pop()
            .expect("one requested instance"))
    }

    /// Allocate disjoint instance regions and scratch in one fixed batch allocation.
    /// Identically configured models are shared after setup. Builders are returned in netlist order.
    pub fn instances(self: &Arc<Self>, names: &[&str]) -> Result<Vec<InstanceBuilder>> {
        let mut ids = Vec::with_capacity(names.len());
        for &name in names {
            let id = self
                .models
                .iter()
                .position(|m| m.name.eq_ignore_ascii_case(name))
                .ok_or_else(|| OsdiError::UnknownModel(name.into()))?;
            ids.push(id);
        }
        InstanceBuilder::allocate(self, &ids)
    }
}

fn region<T>(off: u32, count: usize, size: usize) -> Result<std::ops::Range<usize>> {
    let start = off as usize;
    if count == 0 {
        return Ok(0..0);
    }
    let end = count
        .checked_mul(size_of::<T>())
        .and_then(|n| start.checked_add(n));
    if !start.is_multiple_of(align_of::<T>()) || end.is_none_or(|e| e > size) {
        return Err(OsdiError::LayoutMismatch(format!(
            "offset {off}, {count} elements of {} bytes in {size} bytes",
            size_of::<T>()
        )));
    }
    Ok(start..end.unwrap())
}

impl Model {
    unsafe fn read<N>(d: &DescriptorFields<N>) -> Result<Self> {
        macro_rules! required {
            ($f:ident) => {
                d.$f.ok_or_else(|| invalid(concat!("null ", stringify!($f))))?
            };
        }
        let count = d.num_nodes as usize;
        if count == 0
            || count == u32::MAX as usize
            || d.num_terminals > d.num_nodes
            || d.num_instance_params > d.num_params
        {
            return Err(invalid("node, terminal or parameter count"));
        }
        let size = d.instance_size as usize;
        let mut slots = vec![
            region::<u32>(d.node_mapping_offset, count, size)?,
            region::<Data>(
                d.jacobian_ptr_resist_offset,
                d.num_jacobian_entries as usize,
                size,
            )?,
            region::<u8>(d.collapsed_offset, d.num_collapsible as usize, size)?,
            region::<u32>(d.state_idx_off, d.num_states as usize, size)?,
        ];
        let mut value_slots = Vec::new();
        if d.bound_step_offset != u32::MAX {
            value_slots.push(region::<f64>(d.bound_step_offset, 1, size)?)
        }
        let check_node = |n: u32| {
            if n >= d.num_nodes {
                Err(OsdiError::InvalidNodeIndex {
                    index: n as usize,
                    count,
                })
            } else {
                Ok(())
            }
        };
        unsafe {
            let model_name = name(d.name)?;
            let mut nodes = Vec::new();
            let mut electrical = Vec::new();
            let mut charge_offsets = Vec::new();
            let mut node_class = Vec::new();
            let descriptor_nodes = array(d.nodes, d.num_nodes, "nodes")?;
            for (i, n) in descriptor_nodes.iter().enumerate() {
                let node_name = name(n.name)?;
                let units =
                    |ptr: *const c_char| (!ptr.is_null()).then(|| CStr::from_ptr(ptr).to_bytes());
                let potential_units = units(n.units);
                let residual_units = units(n.residual_units);
                // HICUM L2 declares its fifth port (local temperature rise)
                // electrical. Other V/A terminals follow their declared units.
                let thermal_port = model_name == "hicumL2va"
                    && d.num_terminals == 5
                    && i == 4
                    && node_name == "tnode"
                    && potential_units == Some(b"V")
                    && residual_units == Some(b"A");
                let class = if n.is_flow {
                    SlotClass::Flow
                } else if potential_units == Some(b"K")
                    || residual_units == Some(b"W")
                    || thermal_port
                {
                    SlotClass::Thermal
                } else if i < d.num_terminals as usize {
                    SlotClass::Terminal
                } else {
                    SlotClass::Internal
                };
                // Generated dimensionless internal equations explicitly use "" for
                // both units. A missing residual discipline on a potential is ambiguous.
                let dimensionless_equation = class == SlotClass::Internal
                    && potential_units == Some(b"")
                    && node_name
                        .strip_prefix("implicit_equation_")
                        .is_some_and(|index| index.parse::<u32>().is_ok());
                if matches!(class, SlotClass::Terminal | SlotClass::Internal)
                    && (residual_units.is_none()
                        || (residual_units == Some(b"") && !dimensionless_equation))
                {
                    return Err(invalid(format!("missing residual_units for {node_name}")));
                }
                // These internal grounded branches store an auxiliary state in
                // electrical-discipline units. Their terminal charge transfers
                // still enter KCL and are checked in every potential column.
                let auxiliary = class == SlotClass::Internal
                    && matches!(
                        (model_name.as_str(), node_name.as_str()),
                        ("mosvar", "n")
                            | ("bsimbulk", "N1")
                            | ("PSP103VA" | "PSP103TVA" | "PSPNQS103VA", "NOI")
                    );
                nodes.push(node_name);
                node_class.push(class);
                charge_offsets.push(n.react_residual_off);
                electrical.push(
                    matches!(class, SlotClass::Terminal | SlotClass::Internal)
                        && residual_units == Some(b"A")
                        && !auxiliary,
                );
                for off in [
                    n.resist_residual_off,
                    n.react_residual_off,
                    n.resist_limit_rhs_off,
                    n.react_limit_rhs_off,
                ] {
                    if off != u32::MAX {
                        value_slots.push(region::<f64>(off, 1, size)?)
                    }
                }
                for (off, callback) in [
                    (n.resist_limit_rhs_off, d.load_limit_rhs_resist),
                    (n.react_limit_rhs_off, d.load_limit_rhs_react),
                ] {
                    if off != u32::MAX && callback.is_none() {
                        return Err(invalid("missing limiter RHS loader"));
                    }
                }
            }
            let jac = array(
                d.jacobian_entries,
                d.num_jacobian_entries,
                "Jacobian entries",
            )?
            .to_vec();
            for j in &jac {
                check_node(j.nodes.node_1)?;
                check_node(j.nodes.node_2)?;
                if j.react_ptr_off != u32::MAX {
                    slots.push(region::<Data>(j.react_ptr_off, 1, size)?);
                } else if j.flags & JACOBIAN_ENTRY_REACT != 0 {
                    return Err(invalid("missing reactive pointer slot"));
                }
            }
            slots.retain(|r| !r.is_empty());
            slots.sort_by_key(|r| r.start);
            if slots.windows(2).any(|p| p[0].end > p[1].start)
                || value_slots.iter().any(|v| {
                    let i = slots.partition_point(|s| s.end <= v.start);
                    slots.get(i).is_some_and(|s| s.start < v.end)
                })
            {
                return Err(OsdiError::LayoutMismatch(
                    "overlapping control fields".into(),
                ));
            }
            let pairs = array(d.collapsible, d.num_collapsible, "collapse pairs")?.to_vec();
            for p in &pairs {
                check_node(p.node_1)?;
                if p.node_2 != GROUND {
                    check_node(p.node_2)?
                }
            }
            let mut noise_nodes = Vec::new();
            let mut noise_sources = Vec::new();
            for source in array(d.noise_sources, d.num_noise_src, "noise sources")? {
                noise_sources.push((name(source.name)?, source.nodes));
                for node in [source.nodes.node_1, source.nodes.node_2] {
                    if node != GROUND {
                        check_node(node)?;
                        let i = node as usize;
                        let n = &descriptor_nodes[i];
                        if node_class[i] == SlotClass::Internal
                            && (source.nodes.node_1 == GROUND || source.nodes.node_2 == GROUND)
                            && n.resist_residual_off == u32::MAX
                            && n.react_residual_off == u32::MAX
                        {
                            node_class[i] = SlotClass::SmallSignal;
                        }
                        if matches!(node_class[i], SlotClass::SmallSignal | SlotClass::Flow)
                            && !noise_nodes.contains(&i)
                        {
                            noise_nodes.push(i);
                        }
                    }
                }
            }
            // A correlated source can drive another residual-free internal
            // equation (for example ddt of the noise voltage). Follow column
            // to row in descriptor space, before any circuit nodes are tied.
            let mut dependents = vec![Vec::new(); count];
            for j in &jac {
                let row = j.nodes.node_1 as usize;
                let n = &descriptor_nodes[row];
                if node_class[row] == SlotClass::Internal
                    && n.resist_residual_off == u32::MAX
                    && n.react_residual_off == u32::MAX
                {
                    dependents[j.nodes.node_2 as usize].push(row);
                }
            }
            let mut cursor = 0;
            while let Some(&node) = noise_nodes.get(cursor) {
                for &row in &dependents[node] {
                    if node_class[row] == SlotClass::Internal {
                        node_class[row] = SlotClass::SmallSignal;
                        noise_nodes.push(row);
                    }
                }
                cursor += 1;
            }
            for (is_electrical, &class) in electrical.iter_mut().zip(&node_class) {
                *is_electrical &= class != SlotClass::SmallSignal;
            }
            if !electrical.iter().any(|&keep| keep) {
                return Err(invalid("no electrical rows for charge conservation"));
            }
            let total = d
                .num_params
                .checked_add(d.num_opvars)
                .ok_or_else(|| invalid("parameter count overflow"))?;
            let mut params = HashMap::new();
            let mut strings = Vec::new();
            let mut non_real_instance_params = Vec::new();
            for (i, p) in array(d.param_opvar, total, "parameters")?
                .iter()
                .enumerate()
            {
                let par = Parameter {
                    id: i as u32,
                    flags: p.flags,
                    len: p.len,
                };
                if p.flags & PARA_KIND_MASK == PARA_KIND_INST
                    && p.flags & PARA_TY_MASK != PARA_TY_REAL
                {
                    non_real_instance_params.push(par);
                }
                if p.flags & (PARA_KIND_MASK | PARA_TY_MASK) == (PARA_KIND_INST | PARA_TY_STR) {
                    if p.len != 0 {
                        return Err(OsdiError::UnsupportedFeature(
                            "instance string arrays".into(),
                        ));
                    }
                    strings.push(par)
                }
                let names = array(
                    p.name,
                    p.num_alias
                        .checked_add(1)
                        .ok_or_else(|| invalid("alias count overflow"))?,
                    "parameter names",
                )?;
                for n in names {
                    params.insert(name(*n)?.to_ascii_lowercase(), par);
                }
            }
            Ok(Self {
                layout: crate::arena::Layout::new(size, count, d.num_states as usize, jac.len())?,
                name: model_name,
                noise_sources,
                noise_nodes,
                spice_rhs_dc: d.load_spice_rhs_dc,
                spice_rhs_tran: d.load_spice_rhs_tran,
                noise: Vec::new(),
                load_noise04: None,
                load_noise_params: None,
                load_noise03: None,
                electrical,
                charge_offsets,
                typed_noise: false,
                uses_abstime: false,
                nodes,
                node_class,
                terminals: d.num_terminals as usize,
                jac,
                pairs,
                params,
                strings,
                last_scatter: Mutex::default(),
                numeric_ranges: OnceLock::new(),
                non_real_instance_params,
                collapsed: d.collapsed_offset,
                mapping: d.node_mapping_offset,
                resist: d.jacobian_ptr_resist_offset,
                states: d.num_states as usize,
                state_idx: d.state_idx_off,
                bound: d.bound_step_offset,
                inst_bytes: size,
                model_bytes: d.model_size as usize,
                access: required!(access),
                setup_model: required!(setup_model),
                setup_instance: required!(setup_instance),
                eval: required!(eval),
                residual: [
                    required!(load_residual_resist),
                    required!(load_residual_react),
                ],
                limit: [d.load_limit_rhs_resist, d.load_limit_rhs_react],
                jr: required!(load_jacobian_resist),
                jq: required!(load_jacobian_react),
            })
        }
    }
}
