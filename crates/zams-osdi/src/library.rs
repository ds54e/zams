use crate::abi::*;
use crate::{InstanceBuilder, OsdiError, Result, ScatterMap, SlotClass};
use libloading::Library;
#[cfg(unix)]
use libloading::os::unix::{Library as UnixLibrary, RTLD_LOCAL, RTLD_NOW};
use std::collections::HashMap;
use std::ffi::{CStr, c_char};
use std::fs::{self, File};
use std::io::{self, BufReader, Read};
use std::path::{Path, PathBuf};
use std::sync::{Arc, LazyLock, Mutex, OnceLock, Weak};

// Share the receipt verifier's SHA-NI dispatch and portable implementation.
#[path = "../../zams-cli/src/compile/sha256.rs"]
pub(crate) mod sha256;

#[derive(Clone, PartialEq, Eq)]
struct FileStamp {
    len: u64,
    modified: std::time::SystemTime,
    #[cfg(unix)]
    identity: (u64, u64, i64, i64),
}

impl FileStamp {
    fn read(meta: fs::Metadata) -> io::Result<Self> {
        Ok(Self {
            len: meta.len(),
            modified: meta.modified()?,
            #[cfg(unix)]
            identity: {
                use std::os::unix::fs::MetadataExt;
                (meta.dev(), meta.ino(), meta.ctime(), meta.ctime_nsec())
            },
        })
    }

    fn check(&self, meta: fs::Metadata) -> io::Result<()> {
        if *self != Self::read(meta)? {
            return Err(io::Error::other("OSDI file changed during load"));
        }
        Ok(())
    }

    // A separate dlopen user or DF_1_NODELETE can keep an image resident
    // past our last dlclose. Compare the mapping containing an initialized
    // ABI symbol with the file we hashed, ignoring the mapping's pathname.
    #[cfg(target_os = "linux")]
    fn check_mapping(&self, address: usize, expected_sha256: &str) -> io::Result<()> {
        let maps = fs::read("/proc/self/maps")?;
        self.verify_mapping(
            &String::from_utf8_lossy(&maps),
            address,
            expected_sha256,
            |path| File::open(path),
        )
    }

    #[cfg(target_os = "linux")]
    fn verify_mapping<R: Read>(
        &self,
        maps: &str,
        address: usize,
        expected_sha256: &str,
        open: impl FnOnce(&str) -> io::Result<R>,
    ) -> io::Result<()> {
        let mapped = maps.lines().find_map(|line| {
            let mut fields = line.split_ascii_whitespace();
            let (lo, hi) = fields.next()?.split_once('-')?;
            let range = usize::from_str_radix(lo, 16).ok()?..usize::from_str_radix(hi, 16).ok()?;
            if !range.contains(&address) {
                return None;
            }
            // Skip permissions and file offset.
            let (major, minor) = fields.nth(2)?.split_once(':')?;
            Some((
                range,
                u64::from_str_radix(major, 16).ok()?,
                u64::from_str_radix(minor, 16).ok()?,
                fields.next()?.parse::<u64>().ok()?,
            ))
        });
        let (dev, ino, ..) = self.identity;
        let mismatch = || io::Error::other("OSDI loaded image differs from verified file");
        let (range, major, minor, mapped_ino) = mapped.ok_or_else(mismatch)?;
        if mapped_ino != ino {
            return Err(mismatch());
        }
        // Linux dev_t interleaves both 32-bit numbers (gnu_dev_major/minor).
        let stat_major = ((dev >> 8) & 0xfff) | ((dev >> 32) & 0xffff_f000);
        let stat_minor = (dev & 0xff) | ((dev >> 12) & 0xffff_ff00);
        if (major, minor) != (stat_major, stat_minor) {
            // btrfs subvolumes and overlayfs can expose different device
            // numbers in maps and stat. Hash the mapping's backing file
            // when procfs permits it. A device mismatch alone is inconclusive.
            let path = format!("/proc/self/map_files/{:x}-{:x}", range.start, range.end);
            let file = match open(&path) {
                Ok(file) => file,
                Err(e)
                    if matches!(
                        e.kind(),
                        io::ErrorKind::PermissionDenied | io::ErrorKind::NotFound
                    ) =>
                {
                    return Ok(());
                }
                Err(e) => return Err(e),
            };
            if sha256::digest(BufReader::new(file))? != expected_sha256 {
                return Err(mismatch());
            }
        }
        Ok(())
    }
}

#[derive(Clone)]
struct Digests {
    sha256: String,
    fnv1a64: u64,
}

// Fold the same chunks into the legacy archive fingerprint as the SHA reader
// fills its buffer. Neither digest needs a second pass or a file-sized Vec.
struct Fingerprint<R> {
    reader: R,
    fnv1a64: u64,
}

impl<R: Read> Read for Fingerprint<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.reader.read(buf)?;
        for &byte in &buf[..n] {
            self.fnv1a64 = (self.fnv1a64 ^ u64::from(byte)).wrapping_mul(0x100000001b3);
        }
        Ok(n)
    }
}

impl Digests {
    fn read(reader: impl Read) -> io::Result<Self> {
        let mut input = Fingerprint {
            reader,
            fnv1a64: 0xcbf29ce484222325,
        };
        let sha256 = sha256::digest(BufReader::new(&mut input))?;
        Ok(Self {
            sha256,
            fnv1a64: input.fnv1a64,
        })
    }
}

#[derive(Default)]
struct RegistryEntry {
    verified: Option<(FileStamp, Digests)>,
    library: Weak<OsdiLibrary>,
    // Arc::into_inner can invalidate the wrapper's Weak while dlopen still
    // owns the image. All handles for this path share a separate lifetime.
    resident: Weak<Digests>,
}

// Serialize first loads of one canonical path only. Never hold the map lock
// over I/O, dlopen, or native callbacks. A receipt check can precede dlopen.
fn registry_entry(path: &Path) -> Arc<Mutex<RegistryEntry>> {
    static REGISTRY: LazyLock<Mutex<HashMap<PathBuf, Arc<Mutex<RegistryEntry>>>>> =
        LazyLock::new(Mutex::default);
    let mut entries = REGISTRY.lock().unwrap_or_else(|p| p.into_inner());
    if let Some(entry) = entries.get(path) {
        return entry.clone();
    }
    if entries.len() >= 128 {
        entries.retain(|_, slot| {
            Arc::strong_count(slot) > 1
                || slot.try_lock().is_ok_and(|e| e.resident.strong_count() > 0)
        });
    }
    let entry = Arc::new(Mutex::new(RegistryEntry::default()));
    entries.insert(path.to_owned(), entry.clone());
    entry
}

impl RegistryEntry {
    fn verify(&mut self, path: &Path) -> io::Result<&Digests> {
        let stamp = FileStamp::read(fs::metadata(path)?)?;
        // Without a Unix file identity, length and mtime alone cannot
        // distinguish a replacement copied with preserved timestamps.
        if !cfg!(unix) || !self.verified.as_ref().is_some_and(|(old, _)| old == &stamp) {
            let file = File::open(path)?;
            stamp.check(file.metadata()?)?;
            let hashes = Digests::read(&file)?;
            stamp.check(file.metadata()?)?;
            stamp.check(fs::metadata(path)?)?;
            // Rebuilding identical bytes is fine. For a changed image,
            // dlopen could return the old mapping under the new digest.
            if let Some(live) = self.resident.upgrade()
                && live.sha256 != hashes.sha256
            {
                return Err(io::Error::other("OSDI file changed while still loaded"));
            }
            self.verified = Some((stamp, hashes));
        }
        Ok(&self.verified.as_ref().unwrap().1)
    }
}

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

impl std::fmt::Display for AbiVersion {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::V0_3 => "0.3",
            Self::V0_4 => "0.4",
            Self::V0_5 => "0.5",
        })
    }
}

/// One declared output, independent of aliases and of any particular bias.
#[derive(Debug)]
pub struct OpvarInfo {
    pub name: String,
    pub units: Option<String>,
    pub description: Option<String>,
}

/// Read-only descriptor metadata in library order. No instance evaluation is needed.
#[derive(Clone, Copy, Debug)]
pub struct ModelInfo<'a> {
    pub name: &'a str,
    pub version: AbiVersion,
    pub descriptor_size: usize,
    pub uses_abstime: bool,
    pub opvars: &'a [OpvarInfo],
    /// Optional extensions unused by operating-point analysis, in ABI order.
    pub unsupported_extensions: &'a [&'static str],
}

#[derive(Clone, Copy)]
pub(crate) struct Parameter {
    pub id: u32,
    pub flags: u32,
    pub len: u32,
}

#[derive(Clone, Copy)]
pub(crate) enum Accept {
    Basic(Accept05),
    WithInfo(Accept05Ext),
}

pub(crate) enum JacobianSource {
    Loaders(Jacobian, JacobianScaled),
    Values(Vec<OsdiJacobianValue>),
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
    pub name: String,
    pub nodes: Vec<String>,
    pub node_class: Vec<SlotClass>,
    pub terminals: usize,
    pub jac: Vec<OsdiJacobianEntry>,
    pub pairs: Vec<OsdiNodePair>,
    pub params: HashMap<String, Parameter>,
    opvars: Vec<OpvarInfo>,
    unsupported_extensions: Vec<&'static str>,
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
    pub jacobian: JacobianSource,
    pub module_flags: u32,
    pub accept: Option<Accept>,
}

// Keep the shared descriptor reads off the Arc refcount's cache line.
// Independent deck builders now acquire references to the same library.
#[repr(align(64))]
pub struct OsdiLibrary {
    pub(crate) explicit_residuals: bool,
    pub(crate) stateless_instance: bool,
    pub(crate) time_independent_charge: bool,
    pub(crate) time_independent_stamp: bool,
    version: AbiVersion,
    pub(crate) descriptor_stride: usize,
    pub(crate) models: Vec<Model>,
    pub(crate) configured: Mutex<crate::arena::ModelCache>,
    _library: Library,
    // Fields drop in declaration order. Keep the registry guard alive
    // through dlclose, even when this value moves out of its Arc.
    digests: Option<Arc<Digests>>,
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
            size_of::<OsdiDescriptor05Values>(),
            size_of::<OsdiDescriptor05Accept>(),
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

unsafe fn read_models(
    lib: &Library,
    version: AbiVersion,
    count: usize,
) -> Result<(usize, Vec<Model>)> {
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
        // this version and stride. The accept signatures differ by stride.
        unsafe {
            let ptr = base_ptr.add(i * stride);
            let (prefix, flags, absdelay_count) = match version {
                AbiVersion::V0_3 => {
                    let d = &*ptr.cast::<OsdiDescriptor>();
                    let mut model = Model::read(d, std::ptr::null())?;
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
            let mut values = std::ptr::null();
            let mut accept = None;
            if version == AbiVersion::V0_5 {
                if stride >= size_of::<OsdiDescriptor05Values>() {
                    values = (*ptr.cast::<OsdiDescriptor05Values>()).jacobian_values;
                }
                if stride == size_of::<OsdiDescriptor05Accept>() {
                    accept = (*ptr.cast::<OsdiDescriptor05Accept>())
                        .accept
                        .map(Accept::Basic);
                } else if stride == size_of::<OsdiDescriptor05Ext>() {
                    let ext = &*ptr.cast::<OsdiDescriptor05Ext>();
                    if ext.transition_count != 0 {
                        return Err(OsdiError::UnsupportedFeature("transition".into()));
                    }
                    if ext.discontinuity_offset != u32::MAX {
                        return Err(OsdiError::UnsupportedFeature("discontinuity".into()));
                    }
                    accept = ext.accept.map(Accept::WithInfo);
                }
            }
            let mut model = Model::read(&prefix.base, values)?;
            if !values.is_null() && matches!(model.jacobian, JacobianSource::Loaders(..)) {
                model.unsupported_extensions.push("jacobian_values");
            }
            if accept.is_some() {
                model.unsupported_extensions.push("accept");
            }
            model.accept = accept;
            model.module_flags = flags;
            model.read_noise(prefix)?;
            models.push(model);
        }
    }
    Ok((stride, models))
}

impl OsdiLibrary {
    /// FNV-1a of the library file, if loaded from a readable path.
    pub fn file_hash(&self) -> Option<u64> {
        self.digests.as_ref().map(|d| d.fnv1a64)
    }

    /// SHA-256 of the same file bytes used for [Self::file_hash].
    pub fn sha256(&self) -> Option<&str> {
        self.digests.as_ref().map(|d| d.sha256.as_str())
    }

    /// Hash a receipt's artifact before running any native code. A subsequent
    /// load reuses both digests only while the file identity remains unchanged.
    pub fn file_sha256(path: &Path) -> io::Result<String> {
        let path = path.canonicalize()?;
        let slot = registry_entry(&path);
        let mut entry = slot.lock().unwrap_or_else(|p| p.into_inner());
        Ok(entry.verify(&path)?.sha256.clone())
    }

    /// Identify the PSP103VA descriptor in the pinned SG13G2 toolchain image.
    pub fn is_pinned_psp103(&self, descriptor: &str) -> bool {
        self.file_hash() == Some(0x5b00_515a_9aa0_55ba)
            && descriptor.eq_ignore_ascii_case("PSP103VA")
    }

    /// Load native code, validate its metadata and qualify every default model at
    /// 300.15 K with distinct terminals. Configured instances can run full
    /// qualification or use a post-setup qualification cache.
    /// On Linux, loading a new image from a canonical path requires readable
    /// `/proc/self/maps` to verify that its mapping matches the hashed file.
    ///
    /// # Safety
    /// The caller trusts the DSO, including its constructors, native pointer extents,
    /// strings, callbacks and allocator ABI. When Jacobian loaders are absent,
    /// the value table must cover every entry and identify initialized real
    /// fields after evaluation. An accept hook may update only instance-local
    /// history and the supplied next state. Independent instances must be thread-safe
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
        let supplied = path.as_ref();
        // A bare loader search name need not refer to the file in cwd.
        let canonical = supplied
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .and_then(|_| supplied.canonicalize().ok());
        let path = canonical.as_deref().unwrap_or(supplied);
        let slot = canonical.as_ref().map(|p| registry_entry(p));
        let mut entry = slot
            .as_ref()
            .map(|s| s.lock().unwrap_or_else(|p| p.into_inner()));
        let load_error = |e: io::Error| OsdiError::LoadFailed(e.to_string());
        let digests = if let Some(entry) = &mut entry {
            if let Some(library) = entry.library.upgrade() {
                entry.verify(path).map_err(load_error)?;
                return Ok(library);
            }
            let resident = entry.resident.upgrade();
            let hashes = entry.verify(path).map_err(load_error)?;
            Some(resident.unwrap_or_else(|| Arc::new(hashes.clone())))
        } else {
            None
        };
        #[cfg(target_os = "linux")]
        preload_libm()?;
        #[cfg(unix)]
        let lib =
            unsafe { UnixLibrary::open(Some(path), RTLD_NOW | RTLD_LOCAL) }.map(Library::from);
        #[cfg(windows)]
        let lib = {
            use libloading::os::windows::{
                LOAD_LIBRARY_SEARCH_DEFAULT_DIRS, LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR,
                Library as WindowsLibrary,
            };
            // LoadLibraryExW accepts native paths, including .osdi files. Search
            // beside an absolute model for dependencies without changing PATH.
            // Bare names retain the platform's usual loader search semantics.
            let flags = if path.is_absolute() {
                LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR | LOAD_LIBRARY_SEARCH_DEFAULT_DIRS
            } else {
                0
            };
            // SAFETY: the caller of load trusts this image and its dependencies.
            unsafe { WindowsLibrary::load_with_flags(path, flags) }.map(Library::from)
        };
        let lib = lib.map_err(|e| OsdiError::LoadFailed(e.to_string()))?;
        unsafe {
            let major = *symbol::<u32>(&lib, "OSDI_VERSION_MAJOR")?;
            let minor_ptr = symbol::<u32>(&lib, "OSDI_VERSION_MINOR")?;
            let minor = *minor_ptr;
            let version = match (major, minor) {
                (0, 3) => AbiVersion::V0_3,
                (0, 4) => AbiVersion::V0_4,
                (0, 5) => AbiVersion::V0_5,
                _ => return Err(OsdiError::UnsupportedVersion { major, minor }),
            };
            #[cfg(target_os = "linux")]
            if let Some(entry) = &entry
                && entry.resident.strong_count() == 0
            {
                let (stamp, hashes) = entry.verified.as_ref().unwrap();
                stamp
                    .check_mapping(minor_ptr.addr(), &hashes.sha256)
                    .map_err(load_error)?;
            }
            let count = *symbol::<u32>(&lib, "OSDI_NUM_DESCRIPTORS")?;
            if count == 0 {
                return Err(OsdiError::NullDescriptor);
            }
            let (descriptor_stride, models) = read_models(&lib, version, count as usize)?;
            static REGISTER: Mutex<()> = Mutex::new(());
            {
                let _lock = REGISTER.lock().unwrap_or_else(|p| p.into_inner());
                crate::limiter::register(&lib)?;
            }
            let declares = |symbol: &[u8]| {
                lib.get::<*const u32>(symbol)
                    .is_ok_and(|p| !p.is_null() && p.is_aligned() && **p == 1)
            };
            let library = Arc::new(Self {
                version,
                // Opt-in for DSOs whose F and Q are independent of Jacobian flags.
                explicit_residuals: lib.get::<Data>(b"ZAMS_OSDI_EXPLICIT_RESIDUALS").is_ok(),
                time_independent_charge: declares(b"ZAMS_OSDI_TIME_INDEPENDENT_CHARGE"),
                time_independent_stamp: declares(b"ZAMS_OSDI_TIME_INDEPENDENT_STAMP"),
                stateless_instance: lib
                    .get::<*const u32>(b"ZAMS_OSDI_STATELESS_INSTANCE")
                    .is_ok_and(|p| !p.is_null() && p.is_aligned() && **p != 0),
                digests,
                descriptor_stride,
                models,
                configured: Mutex::default(),
                _library: lib,
            });
            if let Some(entry) = &entry {
                entry
                    .verified
                    .as_ref()
                    .unwrap()
                    .0
                    .check(fs::metadata(path).map_err(load_error)?)
                    .map_err(load_error)?;
            }
            let cache = crate::QualificationCache::default();
            for (id, model) in library.models.iter().enumerate() {
                let terminals: Vec<_> = (0..model.terminals as u32).collect();
                let builder = InstanceBuilder::allocate(&library, &[id])?.pop().unwrap();
                if cache.disk_enabled() {
                    builder.setup_cached(
                        300.15,
                        &terminals,
                        terminals.len() as u32,
                        300.15,
                        1e-12,
                        &cache,
                    )?;
                } else {
                    builder.setup(300.15, &terminals, terminals.len() as u32)?;
                }
            }
            if let Some(entry) = &mut entry {
                entry.resident = Arc::downgrade(library.digests.as_ref().unwrap());
                entry.library = Arc::downgrade(&library);
            }
            Ok(library)
        }
    }

    pub fn version(&self) -> AbiVersion {
        self.version
    }
    /// Whether the adapter guarantees time independence of the full stamp.
    pub fn has_time_independent_stamp(&self) -> bool {
        self.time_independent_stamp
    }
    /// Recognize both adapter markers for diagnostics. Solver eligibility
    /// still requires the explicit charge guarantee and purity checks.
    pub fn has_time_independence_marker(&self) -> bool {
        self.time_independent_stamp || self.time_independent_charge
    }
    pub fn model_names(&self) -> impl Iterator<Item = &str> {
        self.models.iter().map(|m| m.name.as_str())
    }
    pub fn model_info(&self) -> impl Iterator<Item = ModelInfo<'_>> {
        self.models.iter().map(|m| ModelInfo {
            name: &m.name,
            version: self.version,
            descriptor_size: self.descriptor_stride,
            uses_abstime: m.module_flags & MODULEFLAG_ABSTIME != 0,
            opvars: &m.opvars,
            unsupported_extensions: &m.unsupported_extensions,
        })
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

fn node_index(node: u32, count: usize) -> Result<usize> {
    let index = node as usize;
    if index >= count {
        return Err(OsdiError::InvalidNodeIndex { index, count });
    }
    Ok(index)
}

impl OsdiNodePair {
    /// Only the second endpoint may name ground, represented by the extra
    /// union-find element just beyond the descriptor nodes.
    pub(crate) fn collapse_indices(self, count: usize) -> Result<(usize, usize)> {
        let a = node_index(self.node_1, count)?;
        let b = if self.node_2 == GROUND {
            count
        } else {
            node_index(self.node_2, count)?
        };
        Ok((a, b))
    }
}

impl Model {
    unsafe fn read<N>(d: &DescriptorFields<N>, values: *const OsdiJacobianValue) -> Result<Self> {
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
                if n.is_flow > 1 {
                    return Err(invalid(format!(
                        "invalid is_flow {} for {node_name}",
                        n.is_flow
                    )));
                }
                let class = if n.is_flow == 1 {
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
                node_index(j.nodes.node_1, count)?;
                node_index(j.nodes.node_2, count)?;
                if j.react_ptr_off != u32::MAX {
                    slots.push(region::<Data>(j.react_ptr_off, 1, size)?);
                } else if j.flags & JACOBIAN_ENTRY_REACT != 0 {
                    return Err(invalid("missing reactive pointer slot"));
                }
            }
            // Prefer the established loaders when both exist. In that case
            // even an opaque extension pointer is never dereferenced.
            let jacobian = match (d.load_jacobian_resist, d.load_jacobian_react) {
                (Some(jr), Some(jq)) => JacobianSource::Loaders(jr, jq),
                _ if !values.is_null() => {
                    let table = array(values, d.num_jacobian_entries, "jacobian_values")?;
                    for (value, entry) in table.iter().zip(&jac) {
                        for (flags, off, bit) in [
                            (value.resist_flags, value.resist_off, JACOBIAN_ENTRY_RESIST),
                            (value.react_flags, value.react_off, JACOBIAN_ENTRY_REACT),
                        ] {
                            if (off != u32::MAX) != (entry.flags & bit != 0) {
                                return Err(invalid("inconsistent jacobian_values contribution"));
                            }
                            if off == u32::MAX {
                                continue;
                            }
                            match flags {
                                PARA_KIND_INST => value_slots.push(region::<f64>(off, 1, size)?),
                                PARA_KIND_MODEL => {
                                    region::<f64>(off, 1, d.model_size as usize)?;
                                }
                                _ => return Err(invalid("invalid jacobian_values flags")),
                            }
                        }
                    }
                    JacobianSource::Values(table.to_vec())
                }
                (None, _) => return Err(invalid("null load_jacobian_resist")),
                _ => return Err(invalid("null load_jacobian_react")),
            };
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
            // Self-pairs and duplicates each have their own setup flag.
            // Validate every endpoint without changing descriptor order.
            let pairs = array(d.collapsible, d.num_collapsible, "collapse pairs")?;
            for p in pairs {
                p.collapse_indices(count)?;
            }
            let pairs = pairs.to_vec();
            let mut noise_nodes = Vec::new();
            let mut noise_sources = Vec::new();
            for source in array(d.noise_sources, d.num_noise_src, "noise sources")? {
                noise_sources.push((name(source.name)?, source.nodes));
                for node in [source.nodes.node_1, source.nodes.node_2] {
                    if node != GROUND {
                        let i = node_index(node, count)?;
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
            let mut opvars = Vec::new();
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
                for (alias, n) in names.iter().enumerate() {
                    let key = name(*n)?;
                    params.insert(key.to_ascii_lowercase(), par);
                    if alias == 0 && p.flags & PARA_KIND_MASK == PARA_KIND_OPVAR {
                        // Missing or invalid optional text must not disqualify a model.
                        let text = |ptr| name(ptr).ok().filter(|s| !s.trim().is_empty());
                        opvars.push(OpvarInfo {
                            name: key,
                            units: text(p.units),
                            description: text(p.description),
                        });
                    }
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
                nodes,
                node_class,
                terminals: d.num_terminals as usize,
                jac,
                pairs,
                params,
                opvars,
                unsupported_extensions: Vec::new(),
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
                jacobian,
                module_flags: 0,
                accept: None,
            })
        }
    }
}

#[test]
fn collapse_indices_reserve_ground_for_the_second_endpoint() {
    let indices = |node_1, node_2| OsdiNodePair { node_1, node_2 }.collapse_indices(3);
    assert_eq!(indices(2, 2), Ok((2, 2)));
    assert_eq!(indices(2, GROUND), Ok((2, 3)));
    for (a, b, bad) in [
        (3, 3, 3),
        (0, 3, 3),
        (GROUND, 0, GROUND),
        (GROUND, GROUND, GROUND),
    ] {
        assert_eq!(
            indices(a, b),
            Err(OsdiError::InvalidNodeIndex {
                index: bad as usize,
                count: 3,
            })
        );
    }
}

#[test]
fn fingerprints_match_the_sha256_and_fnv1a64_vectors() {
    let d = Digests::read(&b"abc"[..]).unwrap();
    assert_eq!(d.fnv1a64, 0xe71fa2190541574b);
    assert_eq!(
        d.sha256,
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );
}

#[cfg(target_os = "linux")]
#[test]
fn mapping_verifies_device_aliases_against_the_backing_file() -> io::Result<()> {
    let stamp = FileStamp {
        len: 3,
        modified: std::time::UNIX_EPOCH,
        // major 0x12345, minor 0x6789abcd
        identity: (0x0001_2678_9ab3_45cd, 42, 0, 0),
    };
    let sha = sha256::digest(&b"abc"[..])?;
    let exact = "00001000-00002000 r--p 00000000 12345:6789abcd 42 /model";
    let no_open = |_: &str| -> io::Result<&[u8]> { panic!("unexpected map_files access") };
    stamp.verify_mapping(exact, 0x1000, &sha, no_open)?;
    assert!(stamp.verify_mapping(exact, 0x2000, &sha, no_open).is_err());
    let other = "1000-2000 r--p 00000000 00:3c 43 /model";
    assert!(stamp.verify_mapping(other, 0x1fff, &sha, no_open).is_err());

    let alias = "00001000-00002000 r--p 00000000 00:3c 42 /model (deleted)";
    stamp.verify_mapping(alias, 0x1fff, &sha, |path| {
        assert_eq!(path, "/proc/self/map_files/1000-2000");
        Ok(&b"abc"[..])
    })?;
    assert!(
        stamp
            .verify_mapping(alias, 0x1000, &sha, |_| Ok(&b"xyz"[..]))
            .is_err()
    );
    for kind in [io::ErrorKind::PermissionDenied, io::ErrorKind::NotFound] {
        stamp.verify_mapping(alias, 0x1000, &sha, |_| Err::<File, _>(kind.into()))?;
    }
    Ok(())
}
