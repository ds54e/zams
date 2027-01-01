use crate::abi::*;
use crate::{InstanceBuilder, OsdiArenaConfig, OsdiError, Result, ScatterMap, SlotClass};
use libloading::Library;
#[cfg(unix)]
use libloading::os::unix::{Library as UnixLibrary, RTLD_LOCAL, RTLD_NOW};
use std::collections::{HashMap, HashSet, VecDeque};
use std::ffi::{CStr, c_char, c_void};
use std::fs::{self, File};
use std::io::{self, BufReader, Read, Write as _};
use std::path::{Path, PathBuf};
use std::sync::{Arc, LazyLock, Mutex, OnceLock, Weak};

mod isa;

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
struct ImageDigest {
    sha256: String,
}

impl ImageDigest {
    fn read(reader: impl Read) -> io::Result<Self> {
        Ok(Self {
            sha256: sha256::digest(BufReader::new(reader))?,
        })
    }

    fn file_hash(&self) -> u64 {
        u64::from_str_radix(&self.sha256[..16], 16).expect("SHA-256 hex prefix")
    }
}

// Split receipt/load callers pass only a path. A descriptor can still be
// written in place, so a digest can be reused only after exact comparison.
// Bound abandoned receipts (including standalone file_sha256 calls) across
// all paths. Never keep a resident Arc alive for a receipt.
struct Receipt {
    path: PathBuf,
    bytes: Vec<u8>,
    digest: ImageDigest,
}

const RECEIPT_BYTES: usize = 32 * 1024 * 1024;
static RECEIPTS: Mutex<VecDeque<Receipt>> = Mutex::new(VecDeque::new());

impl Receipt {
    fn take(path: &Path) -> Option<Self> {
        let mut receipts = RECEIPTS.lock().unwrap_or_else(|p| p.into_inner());
        let i = receipts.iter().position(|r| r.path == path)?;
        receipts.remove(i)
    }

    fn save(self) {
        let mut receipts = RECEIPTS.lock().unwrap_or_else(|p| p.into_inner());
        let mut size = receipts.iter().map(|r| r.bytes.capacity()).sum::<usize>();
        while receipts.len() >= 16 || size + self.bytes.capacity() > RECEIPT_BYTES {
            let Some(old) = receipts.pop_front() else {
                return;
            };
            size -= old.bytes.capacity();
        }
        receipts.push_back(self);
    }

    fn verify(self, mut reader: impl Read) -> io::Result<ImageDigest> {
        let mut buf = [0; 16384];
        let mut matched = 0;
        for chunk in self.bytes.chunks(buf.len()) {
            let part = &mut buf[..chunk.len()];
            reader.read_exact(part)?;
            if part != chunk {
                // A standalone fingerprint does not pin a path. Hash the
                // current contents without rereading the identical prefix.
                let prefix = &self.bytes[..matched];
                return ImageDigest::read(prefix.chain(&*part).chain(reader));
            }
            matched += chunk.len();
        }
        if reader.read(&mut buf[..1])? != 0 {
            return Err(io::Error::other("OSDI file changed during load"));
        }
        Ok(self.digest)
    }
}

#[derive(Default)]
struct RegistryEntry {
    library: Weak<OsdiLibrary>,
    // Arc::into_inner can invalidate the wrapper's Weak while dlopen still
    // owns the image. All handles for this path share a separate lifetime.
    resident: Weak<ImageDigest>,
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
    fn verify(
        &self,
        path: &Path,
        image: &Path,
        for_receipt: bool,
    ) -> io::Result<(FileStamp, Arc<ImageDigest>)> {
        // Stamps can detect a change during a read, but even ctime can
        // repeat on coarse filesystems. Verify every byte, even on a hit.
        let file = File::open(image)?;
        let stamp = FileStamp::read(file.metadata()?)?;
        let previous = Receipt::take(path);
        let mut snapshot = None;
        let digest =
            if for_receipt && stamp.len < RECEIPT_BYTES as u64 && self.resident.strong_count() == 0
            {
                let mut bytes = Vec::with_capacity(stamp.len as usize + 1);
                (&file).take(stamp.len + 1).read_to_end(&mut bytes)?;
                if bytes.len() as u64 != stamp.len {
                    return Err(io::Error::other("OSDI file changed during load"));
                }
                let digest = match previous {
                    Some(r) if r.bytes == bytes => r.digest,
                    _ => ImageDigest {
                        sha256: sha256::digest(bytes.as_slice())?,
                    },
                };
                snapshot = Some(bytes);
                digest
            } else if let Some(r) = previous.filter(|r| r.bytes.len() as u64 == stamp.len) {
                r.verify(&file)?
            } else {
                ImageDigest::read(&file)?
            };
        stamp.check(file.metadata()?)?;
        stamp.check(fs::metadata(image)?)?;
        // dlopen can return an existing mapping. Keep its guard alive
        // across the load, including when the wrapper was moved out of Arc.
        if let Some(live) = self.resident.upgrade() {
            if live.sha256 != digest.sha256 {
                return Err(io::Error::other("OSDI file changed while still loaded"));
            }
            return Ok((stamp, live));
        }
        if let Some(bytes) = snapshot {
            Receipt {
                path: path.to_owned(),
                bytes,
                digest: digest.clone(),
            }
            .save();
        }
        Ok((stamp, Arc::new(digest)))
    }
}

// A pathname check after dlopen is too late for constructors. Seal the
// snapshot before hashing it, then pass that same image to the loader.
#[cfg(target_os = "linux")]
struct SealedImage {
    file: Option<File>,
    source: PathBuf,
    path: PathBuf,
}

// glibc can retain a DF_1_NODELETE object after dlclose and look it up
// again by its original /proc/self/fd/N string. Reserve exactly those
// descriptors whose mappings survive, so N cannot name a different image.
#[cfg(target_os = "linux")]
static RETAINED: Mutex<Vec<(PathBuf, File)>> = Mutex::new(Vec::new());

#[cfg(target_os = "linux")]
impl Drop for SealedImage {
    fn drop(&mut self) {
        use std::os::unix::fs::MetadataExt;
        let Some(file) = self.file.take() else { return };
        let mapped = || -> io::Result<bool> {
            let inode = file.metadata()?.ino().to_string();
            let maps = fs::read("/proc/self/maps")?;
            Ok(String::from_utf8_lossy(&maps).lines().any(|line| {
                line.contains("/memfd:zams-osdi")
                    && line.split_ascii_whitespace().nth(4) == Some(&inode)
            }))
        };
        if mapped().unwrap_or(true) {
            RETAINED
                .lock()
                .unwrap_or_else(|e| e.into_inner())
                .push((std::mem::take(&mut self.source), file));
        }
    }
}

#[cfg(target_os = "linux")]
impl SealedImage {
    fn create_memfd(mut create: impl FnMut(u32) -> io::Result<File>) -> io::Result<File> {
        const MFD_CLOEXEC: u32 = 1;
        const MFD_ALLOW_SEALING: u32 = 2;
        const MFD_EXEC: u32 = 0x0010;
        const EINVAL: i32 = 22;

        // vm.memfd_noexec=1 requires explicit execution for dlopen. Only
        // retry on older kernels that reject the unknown MFD_EXEC flag.
        let flags = MFD_CLOEXEC | MFD_ALLOW_SEALING;
        match create(flags | MFD_EXEC) {
            Err(e) if e.raw_os_error() == Some(EINVAL) => create(flags),
            result => result,
        }
    }

    fn copy(path: &Path) -> io::Result<Self> {
        use std::os::fd::{AsRawFd, FromRawFd};
        // SAFETY: These declarations use the Linux libc signatures for descriptor creation and
        // sealing.
        unsafe extern "C" {
            fn memfd_create(name: *const c_char, flags: u32) -> i32;
            fn fcntl(fd: i32, cmd: i32, ...) -> i32;
        }
        const F_ADD_SEALS: i32 = 1033;
        const SEAL_WRITE_GROW_SHRINK_SEAL: i32 = 0x0f;

        let mut input = File::open(path)?;
        let source = FileStamp::read(input.metadata()?)?;
        if !input.metadata()?.is_file() {
            return Err(io::Error::other("OSDI requires a regular file"));
        }
        let image = |file: File| Self {
            path: format!("/proc/self/fd/{}", file.as_raw_fd()).into(),
            source: path.to_owned(),
            file: Some(file),
        };
        let retained = {
            let mut list = RETAINED.lock().unwrap_or_else(|e| e.into_inner());
            list.iter()
                .position(|(name, _)| name == path)
                .map(|index| list.swap_remove(index).1)
        };
        if let Some(file) = retained {
            let retained = image(file);
            if sha256::digest(BufReader::new(&input))?
                != sha256::digest(BufReader::new(File::open(&retained.path)?))?
            {
                return Err(io::Error::other("OSDI file changed while still mapped"));
            }
            source.check(input.metadata()?)?;
            return Ok(retained);
        }
        let mut file = Self::create_memfd(|flags| {
            // SAFETY: the name is NUL terminated and a successful call returns
            // a new descriptor owned solely by the File below.
            let fd = unsafe { memfd_create(c"zams-osdi".as_ptr(), flags) };
            if fd < 0 {
                return Err(io::Error::last_os_error());
            }
            // SAFETY: A successful memfd_create transfers sole ownership of a fresh descriptor.
            Ok(unsafe { File::from_raw_fd(fd) })
        })?;
        let fd = file.as_raw_fd();
        if io::copy(&mut (&mut input).take(source.len), &mut file)? != source.len {
            return Err(io::Error::other("OSDI file changed during load"));
        }
        source.check(input.metadata()?)?;
        // SAFETY: F_ADD_SEALS takes an integer bit mask on this live fd.
        if unsafe { fcntl(fd, F_ADD_SEALS, SEAL_WRITE_GROW_SHRINK_SEAL) } < 0 {
            return Err(io::Error::last_os_error());
        }
        Ok(image(file))
    }
}

/// Supply a private staging root on hosts without Linux sealed files.
#[cfg(not(target_os = "linux"))]
static STAGING_ROOT: OnceLock<PathBuf> = OnceLock::new();
#[cfg(not(target_os = "linux"))]
pub fn set_staging_directory(path: PathBuf) {
    let _ = STAGING_ROOT.set(path);
}

// Other hosts load an exclusive copy in a fresh private directory. Retain
// its name until the library has been closed (particularly on Windows).
#[cfg(not(target_os = "linux"))]
struct SealedImage {
    path: PathBuf,
    #[cfg(windows)]
    guard: Option<File>,
}

#[cfg(not(target_os = "linux"))]
impl SealedImage {
    fn copy(path: &Path) -> io::Result<Self> {
        use std::sync::atomic::{AtomicU64, Ordering};
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let builder = fs::DirBuilder::new();
        #[cfg(unix)]
        let builder = {
            use std::os::unix::fs::DirBuilderExt;
            let mut builder = builder;
            builder.mode(0o700);
            builder
        };
        let base = crate::canonical::clean_canonicalize(
            STAGING_ROOT
                .get()
                .ok_or_else(|| io::Error::other("OSDI host must supply a staging directory"))?,
        )?;
        let dir = loop {
            let n = NEXT.fetch_add(1, Ordering::Relaxed);
            let dir = base.join(format!("zams-osdi-{}-{n}", std::process::id()));
            match builder.create(&dir) {
                Ok(()) => break dir,
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e),
            }
        };
        let image = Self {
            path: dir.join("model.osdi"),
            #[cfg(windows)]
            guard: None,
        };
        let mut input = File::open(path)?;
        let source = FileStamp::read(input.metadata()?)?;
        if !input.metadata()?.is_file() {
            return Err(io::Error::other("OSDI requires a regular file"));
        }
        let mut file = File::create_new(&image.path)?;
        if io::copy(&mut (&mut input).take(source.len), &mut file)? != source.len {
            return Err(io::Error::other("OSDI file changed during copy"));
        }
        source.check(input.metadata()?)?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            file.set_permissions(fs::Permissions::from_mode(0o400))?;
        }
        drop(file);
        #[cfg(windows)]
        let image = {
            use std::os::windows::fs::OpenOptionsExt;
            let mut image = image;
            // FILE_SHARE_READ denies writes and replacement during verification and loading.
            image.guard = Some(File::options().read(true).share_mode(1).open(&image.path)?);
            image
        };
        Ok(image)
    }
}

#[cfg(not(target_os = "linux"))]
impl Drop for SealedImage {
    fn drop(&mut self) {
        #[cfg(windows)]
        drop(self.guard.take());
        let _ = fs::remove_file(&self.path);
        let _ = fs::remove_dir(self.path.parent().unwrap());
    }
}

#[cfg(target_os = "linux")]
fn preload_libm() -> Result<()> {
    // OpenVAF-Reloaded emits no DT_NEEDED for libm. Keep its symbols available
    // globally for all subsequently loaded models.
    use libloading::os::unix::RTLD_GLOBAL;
    static LIBM: OnceLock<std::result::Result<UnixLibrary, String>> = OnceLock::new();
    LIBM.get_or_init(|| {
        // SAFETY: The platform libm and its constructors are trusted system dependencies. The
        // static handle keeps its symbols live.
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

/// One operating-point output, independent of any particular bias.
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
    pub structural: bool,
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

// OpenVAF can leave a switched V/I branch's residual units empty. Both
// noise sources then target the same row, with no per-source discipline.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FlowResidual {
    Voltage,
    Current,
    Ambiguous,
}

impl FlowResidual {
    fn from_units(units: Option<&[u8]>) -> Self {
        match units {
            Some(b"V") => Self::Voltage,
            Some(b"A") => Self::Current,
            _ => Self::Ambiguous,
        }
    }
}

/// Candidate implicit ground storage in a reciprocal capacitor network.
/// Keep the original descriptor indices, before pins are tied or grounded.
#[derive(Debug)]
pub(crate) struct Shunt {
    pub diagonal: usize,
    pub coupling: Vec<(usize, usize)>,
}

fn ground_storage(
    jac: &[OsdiJacobianEntry],
    node_class: &[SlotClass],
    charge_offsets: &[u32],
    electrical: &mut [bool],
) -> Vec<Shunt> {
    let count = electrical.len();
    // Work in descriptor space. A diagonal-only storage row can
    // also drive a balanced pair of controlled terminal charges.
    // Keep those terminal rows in the column sum. A single outgoing
    // entry could instead be the return of I(n,b) <+ ddt(Q(V(n))).
    let mut rows = vec![Vec::new(); count];
    let mut columns = vec![Vec::new(); count];
    for (k, entry) in jac.iter().enumerate() {
        if entry.react_ptr_off != u32::MAX {
            let row = entry.nodes.node_1 as usize;
            let col = entry.nodes.node_2 as usize;
            rows[row].push((col, k));
            columns[col].push((row, k));
        }
    }
    let mut shunts = Vec::new();
    let mut isolated = Vec::new();
    for i in 0..count {
        if !electrical[i] || charge_offsets[i] == u32::MAX {
            continue;
        }
        let Some(&(_, diagonal)) = rows[i].iter().find(|&&(j, _)| j == i) else {
            continue;
        };
        if rows[i].len() == 1 {
            if columns[i].len() == 1 {
                electrical[i] = false;
                isolated.push(Shunt {
                    diagonal,
                    coupling: Vec::new(),
                });
            } else if node_class[i] == SlotClass::Internal
                && columns[i].len() >= 3
                && columns[i].iter().all(|&(r, _)| electrical[r])
            {
                electrical[i] = false;
            }
            continue;
        }
        if rows[i].len() != columns[i].len() {
            continue;
        }
        let coupling = rows[i]
            .iter()
            .filter(|&&(j, _)| j != i)
            .map(|&(j, k)| {
                if !electrical[j] || !rows[j].iter().any(|&(c, _)| c == j) {
                    return None;
                }
                columns[i]
                    .iter()
                    .find(|&&(r, _)| r == j)
                    .map(|&(_, reverse)| (k, reverse))
            })
            .collect::<Option<Vec<_>>>();
        if let Some(coupling) = coupling {
            shunts.push(Shunt { diagonal, coupling });
        }
    }
    // An isolated capacitor can share a loaded residual with a coupled
    // row after pin mapping. Alone it needs no coupled storage check.
    if !shunts.is_empty() {
        shunts.extend(isolated);
    }
    shunts
}

pub(crate) struct Model {
    pub layout: crate::arena::Layout,
    pub noise_sources: Vec<(String, OsdiNodePair)>,
    pub noise_nodes: Vec<usize>,
    pub missing_noise_power: bool,
    pub psp_noise_branch: Option<(usize, usize)>,
    pub spice_rhs_dc: Option<unsafe extern "C" fn(Data, Data, *mut f64, *mut f64)>,
    pub spice_rhs_tran: Option<unsafe extern "C" fn(Data, Data, *mut f64, *mut f64, f64)>,
    pub noise: Vec<crate::noise::NoiseEntry>,
    pub load_noise04: Option<Noise04>,
    pub load_noise_params: Option<NoiseParams>,
    pub load_noise03: Option<Noise03>,
    pub electrical: Vec<bool>,
    pub shunts: Arc<[Shunt]>,
    pub non_voltage_potentials: Vec<usize>,
    pub reference_nodes: Vec<usize>,
    pub implicit_states: Vec<usize>,
    pub charge_offsets: Vec<u32>,
    pub typed_noise: bool,
    pub name: String,
    pub nodes: Vec<String>,
    pub node_class: Vec<SlotClass>,
    pub flow_residual: Vec<FlowResidual>,
    pub terminals: usize,
    pub jac: Vec<OsdiJacobianEntry>,
    pub pairs: Vec<OsdiNodePair>,
    pub params: HashMap<String, Parameter>,
    pub outputs: HashMap<String, Parameter>,
    pub psp_pins: bool,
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
    pub shared_size_words: usize,
    pub model_bytes: usize,
    pub access: Access,
    pub setup_model: SetupModel,
    pub setup_instance: SetupInstance,
    pub eval: Eval,
    pub residual: [Load; 2],
    pub limit: [Option<Load>; 2],
    pub jacobian: JacobianSource,
    pub events: EventSlots,
    pub module_flags: u32,
    pub accept: Option<Accept>,
}

// Keep the shared descriptor reads off the Arc refcount's cache line.
// Independent deck builders now acquire references to the same library.
#[repr(align(64))]
pub struct OsdiLibrary {
    source: PathBuf,
    lifecycle: &'static str,
    pub(crate) eval_batch: Option<EvalBatch>,
    pub(crate) set_bypass: Option<crate::arena::SetBypass>,
    pub(crate) bsim4_overwrite: bool,
    pub(crate) ax_resident: bool,
    pub(crate) mx_hot: bool,
    pub(crate) bypass_offset: usize,
    pub(crate) bypass_words: usize,
    pub(crate) explicit_residuals: bool,
    pub(crate) stateless_instance: bool,
    pub(crate) time_independent_charge: bool,
    pub(crate) time_independent_stamp: bool,
    version: AbiVersion,
    pub(crate) descriptor_stride: usize,
    pub(crate) models: Vec<Model>,
    pub(crate) configured: Mutex<crate::arena::ModelCache>,
    _library: Library,
    // Keep the loader's private name unique until dlclose.
    _image: SealedImage,
    // Fields drop in declaration order. Keep the registry guard alive
    // through dlclose, even when this value moves out of its Arc.
    digest: Option<Arc<ImageDigest>>,
}

pub(crate) fn invalid(s: impl Into<String>) -> OsdiError {
    OsdiError::InvalidDescriptor(s.into())
}

unsafe fn symbol<T>(lib: &Library, name: &'static str) -> Result<*mut T> {
    // SAFETY: The caller supplies the ABI data-symbol type. No pointee is accessed before the
    // null and alignment checks.
    let p = unsafe { lib.get::<*mut T>(name.as_bytes()) }
        .map_err(|_| OsdiError::MissingSymbol(name))?;
    if p.is_null() || !p.is_aligned() {
        return Err(invalid(name));
    }
    Ok(*p)
}

// A lookup can resolve a dependency's symbol or a forwarded export. Compare
// loaded image bases, since even identical paths can describe distinct loads.
#[cfg(any(
    target_os = "linux",
    target_os = "macos",
    target_os = "freebsd",
    target_os = "openbsd",
    target_os = "netbsd",
    target_os = "dragonfly",
    target_os = "android"
))]
fn image_base(address: *const c_void) -> Option<*mut c_void> {
    #[repr(C)]
    #[derive(Default)]
    struct DlInfo {
        dli_fname: *const c_char,
        dli_fbase: *mut c_void,
        dli_sname: *const c_char,
        dli_saddr: *mut c_void,
    }
    // SAFETY: Dl_info and dladdr use the platform C ABI.
    unsafe extern "C" {
        fn dladdr(address: *const c_void, info: *mut DlInfo) -> std::ffi::c_int;
    }
    let mut info = DlInfo::default();
    // SAFETY: info matches the native Dl_info layout. We only compare bases
    // while the library is loaded and never dereference the returned pointers.
    let ok = unsafe { dladdr(address, &mut info) };
    (ok != 0 && !info.dli_fbase.is_null()).then_some(info.dli_fbase)
}

// Other Unix targets need not provide dladdr or the same Dl_info ABI.
#[cfg(all(
    unix,
    not(any(
        target_os = "linux",
        target_os = "macos",
        target_os = "freebsd",
        target_os = "openbsd",
        target_os = "netbsd",
        target_os = "dragonfly",
        target_os = "android"
    ))
))]
fn image_base(_: *const c_void) -> Option<*mut c_void> {
    None
}

#[cfg(windows)]
fn image_base(address: *const c_void) -> Option<*mut c_void> {
    const GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS: u32 = 0x4;
    const GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT: u32 = 0x2;
    #[link(name = "kernel32")]
    // SAFETY: The declaration uses the Win32 calling convention and pointer-width module handle.
    unsafe extern "system" {
        fn GetModuleHandleExW(flags: u32, address: *const u16, module: *mut *mut c_void) -> i32;
    }
    let flags =
        GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT;
    let mut module = std::ptr::null_mut();
    // SAFETY: FROM_ADDRESS treats the second argument as an address.
    // The library stays loaded throughout the comparison.
    let ok = unsafe { GetModuleHandleExW(flags, address.cast(), &mut module) };
    (ok != 0 && !module.is_null()).then_some(module)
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
    // SAFETY: The caller guarantees initialized, contiguous DSO storage for the returned
    // lifetime. Null, alignment and slice extent were checked above.
    Ok(unsafe { std::slice::from_raw_parts(ptr, n as usize) })
}

pub(crate) unsafe fn name(ptr: *const c_char) -> Result<String> {
    if ptr.is_null() {
        return Err(invalid("null name"));
    }
    // SAFETY: The caller guarantees a live NUL-terminated native name and null was rejected
    // above.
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
    // SAFETY: The optional ABI symbol denotes a u32 data object. Its address is validated before
    // reading.
    let stride = match unsafe { lib.get::<*const u32>(b"OSDI_DESCRIPTOR_SIZE") } {
        // SAFETY: The guard checked the live u32 symbol for null and alignment.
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

#[derive(Default)]
pub(crate) struct EventSlots {
    pub discontinuity: Option<u32>,
    pub transitions: Vec<OsdiTransition>,
    pub delays: Vec<OsdiAbsDelay>,
}

fn check_module_flags(flags: u32, version: AbiVersion, accept: bool) -> Result<()> {
    for (bit, feature) in [
        (MODULEFLAG_HIDDEN_STATE, "hidden_state"),
        (MODULEFLAG_INITIAL_STEP, "initial_step"),
        (MODULEFLAG_FINAL_STEP, "final_step"),
    ] {
        if flags & bit != 0
            && (version != AbiVersion::V0_5 || (bit == MODULEFLAG_HIDDEN_STATE && !accept))
        {
            return Err(OsdiError::UnsupportedFeature(feature.into()));
        }
    }
    let unknown = flags
        & !(MODULEFLAG_ABSTIME
            | MODULEFLAG_COMPACT
            | MODULEFLAG_HIDDEN_STATE
            | MODULEFLAG_INITIAL_STEP
            | MODULEFLAG_FINAL_STEP);
    if unknown != 0 {
        return Err(OsdiError::UnsupportedFeature(format!(
            "module flags {unknown:#x}"
        )));
    }
    Ok(())
}

// Only these known V/A-typed nodes represent a temperature rise. In
// particular, four-terminal VBIC keeps dt internal, after the substrate.
fn thermal_override(model: &str, terminals: u32, i: usize, node: &str) -> bool {
    use crate::{VBIC_4T, VBIC_5T, VBIC_GENERIC};
    if matches!(model, "hicumL0va" | "hicumL2va") {
        return terminals == 5 && i == 4 && node == "tnode";
    }
    match (crate::vbic_module(model), terminals, node) {
        (Some(VBIC_GENERIC | VBIC_5T), 5, "dt") => i == 4,
        (Some(VBIC_GENERIC | VBIC_4T), 4, "dt") => i >= 4,
        _ => false,
    }
}

#[derive(Default)]
struct Domains {
    thermal_natures: Vec<bool>,
    thermal_disciplines: Vec<bool>,
}
impl Domains {
    fn thermal(&self, reference: &OsdiNatureRef) -> Result<bool> {
        let table = match reference.ref_type {
            0 => return Ok(false),
            1 => &self.thermal_natures,
            2 | 3 => &self.thermal_disciplines,
            _ => return Err(invalid("invalid nature reference type")),
        };
        table
            .get(reference.index as usize)
            .copied()
            .ok_or_else(|| invalid("invalid nature or discipline index"))
    }
}

unsafe fn read_models(
    base_ptr: *const u8,
    stride: usize,
    version: AbiVersion,
    count: usize,
    shared_size: usize,
    domains: &Domains,
) -> Result<Vec<Model>> {
    // symbol rejects null. All allowed strides preserve 8-byte alignment.
    if base_ptr.is_null()
        || !base_ptr.addr().is_multiple_of(8)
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
        // SAFETY: The trusted DSO supplies count records. Checked strides bound and align every
        // offset and select the fields and callback signatures present.
        unsafe {
            let ptr = base_ptr.add(i * stride);
            let (prefix, flags, absdelay_count) = match version {
                AbiVersion::V0_3 => {
                    let d = &*ptr.cast::<OsdiDescriptor>();
                    let mut model =
                        Model::read(d, std::ptr::null(), 0, &[], EventSlots::default())?;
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
            let mut events = EventSlots::default();
            if absdelay_count != 0 && version != AbiVersion::V0_5 {
                return Err(OsdiError::UnsupportedFeature("absdelay".into()));
            }
            let mut values = std::ptr::null();
            let mut accept = None;
            if version == AbiVersion::V0_5 {
                let d = &*ptr.cast::<OsdiDescriptor05>();
                if absdelay_count != 0 && d.absdelays.is_null() {
                    return Err(OsdiError::UnsupportedFeature("absdelay".into()));
                }
                events.delays = array(d.absdelays, absdelay_count, "absdelays")?.to_vec();
                if stride >= size_of::<OsdiDescriptor05Values>() {
                    values = (*ptr.cast::<OsdiDescriptor05Values>()).jacobian_values;
                }
                if stride == size_of::<OsdiDescriptor05Accept>() {
                    accept = (*ptr.cast::<OsdiDescriptor05Accept>())
                        .accept
                        .map(Accept::Basic);
                } else if stride == size_of::<OsdiDescriptor05Ext>() {
                    let ext = &*ptr.cast::<OsdiDescriptor05Ext>();
                    if ext.transition_count != 0
                        && (ext.transitions.is_null() || ext.accept.is_none())
                    {
                        return Err(OsdiError::UnsupportedFeature("transition".into()));
                    }
                    events.transitions =
                        array(ext.transitions.cast(), ext.transition_count, "transitions")?
                            .to_vec();
                    if ext.discontinuity_offset == prefix.base.node_mapping_offset {
                        return Err(OsdiError::UnsupportedFeature("discontinuity".into()));
                    }
                    events.discontinuity =
                        (ext.discontinuity_offset != u32::MAX).then_some(ext.discontinuity_offset);
                    accept = ext.accept.map(Accept::WithInfo);
                }
            }
            check_module_flags(flags, version, accept.is_some())?;
            let mut thermal = Vec::new();
            if version == AbiVersion::V0_5 {
                for refs in [prefix.unknown_nature, prefix.residual_nature] {
                    if !refs.is_null() {
                        let refs = array(
                            refs.cast::<OsdiNatureRef>(),
                            prefix.base.num_nodes,
                            "nature references",
                        )?;
                        thermal.resize(refs.len(), false);
                        for (slot, reference) in thermal.iter_mut().zip(refs) {
                            *slot |= domains.thermal(reference)?;
                        }
                    }
                }
            }
            let mut model = Model::read(&prefix.base, values, shared_size, &thermal, events)?;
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
    Ok(models)
}

impl OsdiLibrary {
    /// First eight SHA-256 bytes as a big-endian integer, for compact fingerprints.
    /// Use [Self::sha256] for identity checks.
    pub fn file_hash(&self) -> Option<u64> {
        self.digest.as_ref().map(|d| d.file_hash())
    }

    /// SHA-256 of the same file bytes used for [Self::file_hash].
    pub fn sha256(&self) -> Option<&str> {
        self.digest.as_ref().map(|d| d.sha256.as_str())
    }

    /// Reopen the private image read-only for legacy checkpoint verification.
    /// Callers must still compare the digest with [Self::sha256].
    #[doc(hidden)]
    pub fn open_image(&self) -> io::Result<File> {
        File::open(&self._image.path)
    }

    /// Zero module flags alone supply no evidence of lifecycle freedom.
    pub fn lifecycle(&self) -> &'static str {
        self.lifecycle
    }

    /// Hash the image that [Self::load] would select, without running native
    /// code. Use [Self::load_with_sha256] to enforce this receipt.
    pub fn file_sha256(path: &Path) -> io::Result<String> {
        let (path, companion) = isa::resolve(path, None)?;
        let slot = registry_entry(&path);
        let entry = slot.lock().unwrap_or_else(|p| p.into_inner());
        let (_, digest) = entry.verify(&path, &path, true)?;
        if companion.is_some_and(|pin| pin != digest.sha256) {
            return Err(io::Error::other("OSDI companion SHA-256 mismatch"));
        }
        Ok(digest.sha256.clone())
    }

    /// Identify the PSP103VA descriptor in the pinned SG13G2 toolchain image.
    pub fn is_pinned_psp103(&self, descriptor: &str) -> bool {
        const PSP103_SHA256: &str =
            "8234100d42604e8848c72149506b360ff39249c2d190ed4fb402f0d45e5aad48";
        self.sha256() == Some(PSP103_SHA256) && descriptor.eq_ignore_ascii_case("PSP103VA")
    }

    /// Load native code and validate every descriptor without invoking model
    /// or instance callbacks. [InstanceBuilder::setup] and its variants run
    /// setup and qualification with the supplied parameters and connections.
    /// Every new library is loaded from a private copy. Bare names resolve
    /// relative to the working directory. Linux requires readable
    /// `/proc/self/maps` to verify that its mapping matches the hashed file.
    /// The paired Linux BSIM4 build selects its digest-bound v3 companion
    /// on supported x86-64 hosts. The named v2 file works on its own.
    ///
    /// # Safety
    /// The caller trusts the DSO, including its constructors, native pointer extents,
    /// strings, callbacks and allocator ABI. When Jacobian loaders are absent,
    /// the value table must cover every entry and identify initialized real
    /// fields after evaluation. An accept hook may update only instance-local
    /// history and the supplied next state. Independent instances must be thread-safe
    /// and movable between threads. After `setup_model`, instance setup, reads and
    /// evaluation must support concurrent access to the same immutable model.
    /// Instance setters must only change instance data. For OSDI 0.5 the setup callbacks must
    /// preserve initialization of the entire zero-filled instance, including
    /// padding, for the bytewise seed probe. Later evaluation may leave
    /// padding uninitialized. Scalar access returns initialized, aligned
    /// slots within the requested blob. The instance may contain only value data except for declared Jacobian slots,
    /// immutable scalar string slots and self-relative scratch in an opted-in
    /// stateless instance. A nonzero ZAMS_OSDI_STATELESS_INSTANCE guarantees
    /// that only OSDI states carry history and private pointers are rebound
    /// after relocation. ZAMS_OSDI_SHARED_SIZE_V1 optionally declares the
    /// byte length of a detachable instance tail. The preceding pointer
    /// selects external storage when non-null. Setup must fully initialize
    /// the tail as plain, bitwise comparable data aligned to u64. Subsequent
    /// callbacks must use the replacement pointer read-only. An optional
    /// ZAMS_OSDI_BYPASS_WORDS_V1 declares an instance prefix of initialized
    /// doubles holding the entire batch anchor. V2 declares the same data
    /// with ZAMS_OSDI_BYPASS_WORDS_V2 and a byte offset given by
    /// ZAMS_OSDI_BYPASS_OFFSET_V2. Identically configured
    /// instances may copy it verbatim between batch calls. OSDI does not
    /// describe private pointers, external mutable state, or an instance destructor.
    /// Native code may not retain temporary arguments or change registered callbacks.
    /// If exported, ZAMS_OSDI_EVAL_BATCH_V1 must follow the BatchLane ABI
    /// in abi.rs, treat common parameters as read-only, and implement eval
    /// followed by the requested additive loads in lane order. It must stop
    /// on fatal, finish or stop before loading that lane or touching later ones.
    /// ZAMS_OSDI_BSIM4_OVERWRITE_V1=1 additionally promises complete
    /// publication under the EVAL_OVERWRITE contract in abi.rs.
    /// OSDI_ZAMS_AX_RESIDENT_V1=1 extends this promise to AX and reports
    /// RET_AX_KEPT only when both resident arrays were left untouched.
    /// Optional OSDI_ZAMS_SET_BYPASS_V1 accepts a private setup card,
    /// radius in µV, history-free flag, reltol and abstol by value. It may
    /// update only that card and may not retain its pointer.
    /// ZAMS_OSDI_MX_HOT_V1 declares the size and layout of MxHot.
    /// With EVAL_MX_HOT the callback must keep the corresponding host
    /// reference synchronized or clear its capabilities on invalidation.
    pub unsafe fn load(path: impl AsRef<Path>) -> Result<Arc<Self>> {
        // SAFETY: the caller provides the native library contract above.
        unsafe { Self::load_inner(path.as_ref(), None) }
    }

    /// Check the complete file against a lowercase hexadecimal SHA-256
    /// receipt before dlopen or reuse of a live library, in one pass.
    /// A bare name is resolved as a file in the current directory.
    /// On Linux a new image is loaded from a sealed memfd. Dependencies
    /// must be independently trusted and discoverable without the original
    /// directory as `$ORIGIN`.
    ///
    /// # Safety
    /// The native library contract of [Self::load] applies.
    pub unsafe fn load_with_sha256(path: impl AsRef<Path>, expected: &str) -> Result<Arc<Self>> {
        // SAFETY: same contract as load, with an additional digest check.
        unsafe { Self::load_inner(path.as_ref(), Some(expected)) }
    }

    /// Use [Self::load_with_sha256] for a supplied receipt, or [Self::load]
    /// when no receipt applies.
    ///
    /// # Safety
    /// The native library contract of [Self::load] applies.
    pub unsafe fn load_with_optional_sha256(
        path: impl AsRef<Path>,
        expected: Option<&str>,
    ) -> Result<Arc<Self>> {
        // SAFETY: The caller guarantees the same native contract for both receipt modes.
        unsafe { Self::load_inner(path.as_ref(), expected) }
    }

    unsafe fn load_inner(supplied: &Path, expected: Option<&str>) -> Result<Arc<Self>> {
        let load_error = |e: io::Error| OsdiError::LoadFailed(e.to_string());
        // A bare name must designate a file too. Never search the dynamic
        // loader's path or hand it the original pathname after verification.
        let (canonical, companion) = isa::resolve(supplied, expected).map_err(load_error)?;
        let expected = expected.or(companion.as_deref());
        let path = canonical.as_path();
        let slot = registry_entry(path);
        let mut entry = slot.lock().unwrap_or_else(|p| p.into_inner());
        let live = entry.library.upgrade();
        let snapshot = live
            .is_none()
            .then(|| SealedImage::copy(path))
            .transpose()
            .map_err(load_error)?;
        let image = snapshot.as_ref().map_or(path, |s| s.path.as_path());
        let (stamp, digest) = entry.verify(path, image, false).map_err(load_error)?;
        if expected.is_some_and(|sha| sha != digest.sha256) {
            return Err(OsdiError::LoadFailed("OSDI SHA-256 mismatch".into()));
        }
        let lifecycle = crate::Lifecycle::admit(path, &digest.sha256)?;
        if let Some(library) = live {
            if library.lifecycle != lifecycle {
                return Err(load_error(io::Error::other(
                    "OSDI lifecycle receipt changed while loaded",
                )));
            }
            return Ok(library);
        }
        let snapshot = snapshot.expect("a new library has a private image");
        let image = &snapshot.path;
        // Report the selected canonical source and the actual image receipt
        // before any constructor can run, including inside a probe process.
        let _ = writeln!(
            std::io::stderr(),
            "OSDI realpath={} SHA-256={}",
            crate::diagnostic_path(path),
            digest.sha256
        );
        #[cfg(target_os = "linux")]
        preload_libm()?;
        #[cfg(unix)]
        let lib =
            // SAFETY: The caller trusts this image, its dependencies and their constructors. The
            // returned library owns the handle.
            unsafe { UnixLibrary::open(Some(image), RTLD_NOW | RTLD_LOCAL) }.map(Library::from);
        #[cfg(windows)]
        let lib = {
            use libloading::os::windows::{
                LOAD_LIBRARY_SEARCH_DEFAULT_DIRS, LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR,
                Library as WindowsLibrary,
            };
            let path = image;
            let flags = LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR | LOAD_LIBRARY_SEARCH_DEFAULT_DIRS;
            // SAFETY: the caller of load trusts this image and its dependencies.
            unsafe { WindowsLibrary::load_with_flags(path, flags) }.map(Library::from)
        };
        let lib = lib.map_err(|e| OsdiError::LoadFailed(e.to_string()))?;
        // SAFETY: The load contract supplies live ABI exports, callback signatures and array
        // extents. Validate symbol addresses, counts and descriptor strides before use and
        // retain the handle with the models.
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
            stamp
                .check_mapping(minor_ptr.addr(), &digest.sha256)
                .map_err(load_error)?;
            let count = *symbol::<u32>(&lib, "OSDI_NUM_DESCRIPTORS")?;
            if count == 0 {
                return Err(OsdiError::NullDescriptor);
            }
            // Report an invalid ABI size even if the descriptor array is absent.
            let descriptor_stride = descriptor_stride(&lib, version)?;
            let descriptors = symbol::<u8>(&lib, "OSDI_DESCRIPTORS")?;
            let descriptor_base = image_base(descriptors.cast());
            let local = |address: *const c_void| {
                !address.is_null()
                    && descriptor_base.is_some_and(|base| image_base(address) == Some(base))
            };
            let marker = |symbol: &[u8]| {
                lib.get::<*const u32>(symbol)
                    .ok()
                    .filter(|p| local(p.cast()) && p.is_aligned())
                    .map(|p| **p)
            };
            let stateless_instance =
                marker(b"ZAMS_OSDI_STATELESS_INSTANCE").is_some_and(|v| v != 0);
            let shared_size = if stateless_instance && count == 1 && version == AbiVersion::V0_4 {
                marker(b"ZAMS_OSDI_SHARED_SIZE_V1").unwrap_or_default() as usize
            } else {
                0
            };
            let mut domains = Domains::default();
            if version == AbiVersion::V0_5 {
                if let Some(len) = marker(b"OSDI_NATURES_LEN").filter(|&n| n != 0) {
                    let ptr = symbol::<OsdiNature>(&lib, "OSDI_NATURES")?;
                    if !local(ptr.cast()) {
                        return Err(invalid("foreign nature table"));
                    }
                    for nature in array(ptr, len, "natures")? {
                        let name = name(nature.name)?;
                        domains.thermal_natures.push(
                            ["temperature", "power", "heatflow"]
                                .iter()
                                .any(|n| name.eq_ignore_ascii_case(n)),
                        );
                    }
                }
                if let Some(len) = marker(b"OSDI_DISCIPLINES_LEN").filter(|&n| n != 0) {
                    let ptr = symbol::<OsdiDiscipline>(&lib, "OSDI_DISCIPLINES")?;
                    if !local(ptr.cast()) {
                        return Err(invalid("foreign discipline table"));
                    }
                    for discipline in array(ptr, len, "disciplines")? {
                        let thermal = name(discipline.name)?.eq_ignore_ascii_case("thermal")
                            || [discipline.potential, discipline.flow]
                                .iter()
                                .any(|&i| domains.thermal_natures.get(i as usize) == Some(&true));
                        domains.thermal_disciplines.push(thermal);
                    }
                }
            }
            let models = read_models(
                descriptors,
                descriptor_stride,
                version,
                count as usize,
                shared_size,
                &domains,
            )?;
            // SPICE folds module names. Check the entire descriptor array
            // before publishing any handle, including the legacy 0.3 path.
            if models.len() > 1 {
                let mut names = HashSet::new();
                for model in &models {
                    if !names.insert(model.name.to_ascii_lowercase()) {
                        return Err(invalid(format!(
                            "duplicate OSDI descriptor {:?} in {}",
                            model.name,
                            crate::diagnostic_path(path)
                        )));
                    }
                }
            }
            let required = match lifecycle {
                "hidden_state" => MODULEFLAG_HIDDEN_STATE,
                "initial_step" => MODULEFLAG_INITIAL_STEP,
                "final_step" => MODULEFLAG_FINAL_STEP,
                _ => 0,
            };
            if required != 0 && !models.iter().any(|m| m.module_flags & required != 0) {
                return Err(OsdiError::UnsupportedFeature(lifecycle.into()));
            }
            static REGISTER: Mutex<()> = Mutex::new(());
            {
                let _lock = REGISTER.lock().unwrap_or_else(|p| p.into_inner());
                crate::limiter::register(&lib)?;
            }
            // V1 shares analysis inputs across a single descriptor. Step
            // bounds, dt/accept and value tables require host work between
            // callbacks, so keep them on the standard descriptor path.
            let eval_batch = match models.as_slice() {
                [m] if version != AbiVersion::V0_5
                    && m.bound == u32::MAX
                    && matches!(m.jacobian, JacobianSource::Loaders(..)) =>
                {
                    lib.get::<Option<EvalBatch>>(b"ZAMS_OSDI_EVAL_BATCH_V1")
                        .ok()
                        .and_then(|f| *f)
                        .filter(|&f| local(f as *const c_void))
                }
                _ => None,
            };
            stamp
                .check(fs::metadata(image).map_err(load_error)?)
                .map_err(load_error)?;
            let (bypass_offset, bypass_words) = match models.as_slice() {
                [m] if stateless_instance && eval_batch.is_some() => {
                    let (off, words) = match marker(b"ZAMS_OSDI_BYPASS_WORDS_V2") {
                        Some(words) => {
                            let off = marker(b"ZAMS_OSDI_BYPASS_OFFSET_V2")
                                .ok_or_else(|| invalid("missing batch anchor offset"))?;
                            (off as usize, words as usize)
                        }
                        None => (
                            0,
                            marker(b"ZAMS_OSDI_BYPASS_WORDS_V1").unwrap_or(0) as usize,
                        ),
                    };
                    if !off.is_multiple_of(align_of::<f64>())
                        || off > m.inst_bytes
                        || words > (m.inst_bytes - off) / size_of::<f64>()
                    {
                        return Err(invalid("batch anchor exceeds instance"));
                    }
                    (off, words)
                }
                _ => (0, 0),
            };
            let bsim4_overwrite = stateless_instance
                && eval_batch.is_some()
                && marker(b"ZAMS_OSDI_BSIM4_OVERWRITE_V1") == Some(1)
                && matches!(models.as_slice(), [m] if m.states == 12 && m.nodes.len() == 11
                    && m.jac.len() == 62 && m.jac.iter().all(|j| j.react_ptr_off != u32::MAX));
            let library = Arc::new(Self {
                source: canonical,
                lifecycle,
                version,
                mx_hot: bsim4_overwrite
                    && marker(b"ZAMS_OSDI_MX_HOT_V1") == Some(size_of::<MxHot>() as u32),
                ax_resident: bsim4_overwrite
                    && bypass_words != 0
                    && marker(b"OSDI_ZAMS_AX_RESIDENT_V1") == Some(1),
                // Optional, private-card callback. Older V1 batch adapters
                // retain their own defaults. Reject dependency symbols.
                set_bypass: if bsim4_overwrite {
                    lib.get::<Option<crate::arena::SetBypass>>(b"OSDI_ZAMS_SET_BYPASS_V1")
                        .ok()
                        .and_then(|f| *f)
                        .filter(|&f| local(f as *const c_void))
                } else {
                    None
                },
                bsim4_overwrite,
                bypass_offset,
                bypass_words,
                eval_batch,
                // Opt-in for DSOs whose F and Q are independent of Jacobian flags.
                explicit_residuals: lib
                    .get::<Data>(b"ZAMS_OSDI_EXPLICIT_RESIDUALS")
                    .is_ok_and(|p| local(*p)),
                time_independent_charge: marker(b"ZAMS_OSDI_TIME_INDEPENDENT_CHARGE") == Some(1),
                time_independent_stamp: marker(b"ZAMS_OSDI_TIME_INDEPENDENT_STAMP") == Some(1),
                stateless_instance,
                digest: Some(digest),
                descriptor_stride,
                models,
                configured: Mutex::default(),
                _library: lib,
                _image: snapshot,
            });
            entry.resident = Arc::downgrade(library.digest.as_ref().unwrap());
            entry.library = Arc::downgrade(&library);
            Ok(library)
        }
    }

    pub fn version(&self) -> AbiVersion {
        self.version
    }

    /// Can ordinary transient AX batches retain separate JR and JQ arrays?
    pub fn has_ax_resident_jacobian(&self) -> bool {
        self.bsim4_overwrite && self.ax_resident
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

    /// Check a provider before binding any cards. Reusing the same loaded
    /// handle is harmless. Distinct providers must have disjoint module
    /// names, even when only their case differs. Report in load order.
    pub fn check_registration<'a>(
        &self,
        previous: impl IntoIterator<Item = &'a Self>,
    ) -> Result<()> {
        for other in previous {
            if std::ptr::eq(self, other) {
                continue;
            }
            for name in self.model_names() {
                if other
                    .model_names()
                    .any(|old| old.eq_ignore_ascii_case(name))
                {
                    return Err(OsdiError::LoadFailed(format!(
                        "duplicate OSDI descriptor {name:?} in {} and {}",
                        crate::diagnostic_path(&other.source),
                        crate::diagnostic_path(&self.source)
                    )));
                }
            }
        }
        Ok(())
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
        self.instance_with_config(name, OsdiArenaConfig::auto(false))
    }

    pub fn instance_with_config(
        self: &Arc<Self>,
        name: &str,
        config: OsdiArenaConfig,
    ) -> Result<InstanceBuilder> {
        Ok(self
            .instances_with_config(&[name], config)?
            .pop()
            .expect("one requested instance"))
    }

    /// Allocate disjoint instance regions and scratch in one fixed batch allocation.
    /// Identically configured models are shared after setup. Builders are returned in netlist order.
    pub fn instances(self: &Arc<Self>, names: &[&str]) -> Result<Vec<InstanceBuilder>> {
        self.instances_with_config(names, OsdiArenaConfig::auto(false))
    }

    pub fn instances_with_config(
        self: &Arc<Self>,
        names: &[&str],
        config: OsdiArenaConfig,
    ) -> Result<Vec<InstanceBuilder>> {
        let mut ids = Vec::with_capacity(names.len());
        for &name in names {
            let id = self
                .models
                .iter()
                .position(|m| m.name.eq_ignore_ascii_case(name))
                .ok_or_else(|| OsdiError::UnknownModel(name.into()))?;
            ids.push(id);
        }
        InstanceBuilder::allocate(self, &ids, config)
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
    /// Descriptor identity survives a setup that grounds every temperature row.
    pub(crate) fn has_thermal_port(&self) -> bool {
        self.node_class.contains(&SlotClass::Thermal)
    }

    unsafe fn read<N>(
        d: &DescriptorFields<N>,
        values: *const OsdiJacobianValue,
        shared_size: usize,
        thermal: &[bool],
        events: EventSlots,
    ) -> Result<Self> {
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
        // Validate all descriptor slots against the shortened allocation.
        let size = (d.instance_size as usize)
            .checked_sub(shared_size)
            .ok_or_else(|| invalid("shared tail exceeds instance"))?;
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
        if shared_size != 0 {
            if !shared_size.is_multiple_of(size_of::<u64>()) || size < size_of::<Data>() {
                return Err(invalid("invalid shared tail layout"));
            }
            slots.push(region::<Data>((size - size_of::<Data>()) as u32, 1, size)?);
        }
        // The host writes transition outputs. Keep these slots disjoint
        // from all callback pointer, mapping and residual fields.
        if let Some(off) = events.discontinuity {
            slots.push(region::<i32>(off, 1, size)?);
        }
        for tr in &events.transitions {
            for off in [
                tr.tbegin_offset,
                tr.tr_offset,
                tr.tf_offset,
                tr.time_tol_offset,
                tr.input_pending_offset,
                tr.input_accepted_offset,
                tr.output_offset,
            ] {
                slots.push(region::<f64>(off, 1, size)?);
            }
        }
        let mut value_slots = Vec::new();
        let mut delay_nodes = HashSet::new();
        for delay in &events.delays {
            for node in [delay.y_node, delay.z_node] {
                node_index(node, count)?;
                if node < d.num_terminals {
                    return Err(invalid("absdelay requires internal nodes"));
                }
                // Setup also checks for distinct nodes collapsed by the card.
                if !delay_nodes.insert(node) {
                    return Err(invalid("duplicate absdelay node"));
                }
            }
            value_slots.push(region::<f64>(delay.td_offset, 1, size)?);
            if delay.maxdelay_offset != u32::MAX {
                value_slots.push(region::<f64>(delay.maxdelay_offset, 1, size)?);
            }
        }
        if d.bound_step_offset != u32::MAX {
            value_slots.push(region::<f64>(d.bound_step_offset, 1, size)?)
        }
        // SAFETY: The trusted library keeps its initialized arrays and NUL-terminated
        // strings live. array checks alignment and representable lengths. num_terminals
        // is bounded by num_nodes, including substrate and temperature pins. region
        // checks each instance offset before an arena can use it.
        unsafe {
            let model_name = name(d.name)?;
            let mut nodes = Vec::new();
            let mut electrical = Vec::new();
            let mut non_voltage_potentials = Vec::new();
            let mut reference_nodes = Vec::new();
            let mut only_non_electrical_terminals = d.num_terminals != 0;
            let mut implicit_states = Vec::new();
            let mut implicit_drives = Vec::new();
            let mut charge_offsets = Vec::new();
            let mut node_class = Vec::new();
            let mut flow_residual = Vec::new();
            let descriptor_nodes = array(d.nodes, d.num_nodes, "nodes")?;
            for (i, n) in descriptor_nodes.iter().enumerate() {
                let node_name = name(n.name)?;
                let units =
                    |ptr: *const c_char| (!ptr.is_null()).then(|| CStr::from_ptr(ptr).to_bytes());
                let potential_units = units(n.units);
                let residual_units = units(n.residual_units);
                let thermal_port = thermal.get(i) == Some(&true)
                    || (potential_units == Some(b"V")
                        && residual_units == Some(b"A")
                        && thermal_override(&model_name, d.num_terminals, i, &node_name));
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
                let non_voltage = matches!(class, SlotClass::Terminal | SlotClass::Internal)
                    && potential_units.is_some_and(|u| !u.is_empty() && u != b"V");
                if non_voltage {
                    non_voltage_potentials.push(i);
                }
                // OpenVAF folds a declared ground into the equations but
                // retains its V/A descriptor. Only a completely unused
                // internal potential can share the reference slot.
                if class == SlotClass::Internal
                    && potential_units == Some(b"V")
                    && residual_units == Some(b"A")
                    && n.resist_residual_off == u32::MAX
                    && n.react_residual_off == u32::MAX
                    && n.resist_limit_rhs_off == u32::MAX
                    && n.react_limit_rhs_off == u32::MAX
                {
                    reference_nodes.push(i);
                }
                if i < d.num_terminals as usize {
                    only_non_electrical_terminals &= class == SlotClass::Thermal || non_voltage;
                }
                // Generated dimensionless internal equations explicitly use "" for
                // both units. A missing residual discipline on a potential is ambiguous.
                let dimensionless_equation = class == SlotClass::Internal
                    && potential_units == Some(b"")
                    && node_name
                        .strip_prefix("implicit_equation_")
                        .is_some_and(|index| index.parse::<u32>().is_ok());
                if dimensionless_equation && residual_units == Some(b"") {
                    if n.react_residual_off != u32::MAX {
                        implicit_states.push(i);
                    } else if n.resist_residual_off == u32::MAX {
                        implicit_drives.push(i);
                    }
                }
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
                    && (matches!(
                        (model_name.as_str(), node_name.as_str()),
                        ("mosvar", "n")
                            | ("bsimbulk", "N1")
                            // Verilog-A revision bae7b09, grounded NQS and trap equations.
                            | ("bsimcmg_va","q")
                            | ("asmhemt","trap1"|"trap2")
                            | ("mvsg_cmc","tr"|"tr1"|"dtrapin2"|"gtrapin2"|"xt1"|"xt2")
                            | ("hisimhv_va"|"hisimhv_n4_va"|"hisimhv_n5_va","qi"|"qb"|"qbd")
                            | ("hicumL2va", "xf1" | "xf2" | "xf" | "n1" | "n2")
                            | ("PSP103VA" | "PSP103TVA" | "PSPNQS103VA", "NOI")
                            | ("PSP104VA", "noi")
                    ) || (matches!(node_name.as_str(), "xf1" | "xf2")
                        && crate::vbic_module(&model_name).is_some()));
                nodes.push(node_name);
                node_class.push(class);
                flow_residual.push(FlowResidual::from_units(residual_units));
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
            let mut jac = array(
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
            // The simulator supplies z - delayed(y) = 0. Append host
            // entries after the native prefix, never bind pointers for them.
            for delay in &events.delays {
                for col in [delay.z_node, delay.y_node] {
                    jac.push(OsdiJacobianEntry {
                        nodes: OsdiNodePair {
                            node_1: delay.z_node,
                            node_2: col,
                        },
                        react_ptr_off: u32::MAX,
                        flags: JACOBIAN_ENTRY_RESIST,
                    });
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
            // Self-pairs and duplicates each have their own setup flag.
            // Validate every endpoint without changing descriptor order.
            let pairs = array(d.collapsible, d.num_collapsible, "collapse pairs")?;
            for p in pairs {
                p.collapse_indices(count)?;
            }
            let pairs = pairs.to_vec();
            if d.num_noise_src != 0 && d.load_noise.is_none() {
                return Err(invalid("missing noise density callback"));
            }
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
            // A control may have a column but no row. Keep both endpoints
            // of every declared connection, even an inactive collapse.
            reference_nodes.retain(|&i| {
                let touches = |p: &OsdiNodePair| p.node_1 as usize == i || p.node_2 as usize == i;
                !jac.iter().any(|j| touches(&j.nodes))
                    && !pairs.iter().any(touches)
                    && !noise_sources.iter().any(|(_, p)| touches(p))
            });
            // Some OpenVAF versions retain the linearized transfer of
            // a shared or scaled noise call but omit the source itself.
            // Require a private residual-free dimensionless equation with
            // just a constant resistive self term and a consumer. The
            // independent frozen RHS still has to verify every gain.
            let mut missing_noise_power = false;
            for i in implicit_drives {
                if node_class[i] != SlotClass::Internal
                    || pairs
                        .iter()
                        .any(|p| p.node_1 as usize == i || p.node_2 as usize == i)
                    || !jac
                        .iter()
                        .any(|j| j.nodes.node_2 as usize == i && j.nodes.node_1 as usize != i)
                {
                    continue;
                }
                let mut row = jac.iter().filter(|j| j.nodes.node_1 as usize == i);
                let Some(diagonal) = row.next() else { continue };
                let constant = JACOBIAN_ENTRY_RESIST | JACOBIAN_ENTRY_RESIST_CONST;
                if row.next().is_none()
                    && diagonal.nodes.node_2 as usize == i
                    && diagonal.flags & constant == constant
                    && diagonal.react_ptr_off == u32::MAX
                {
                    missing_noise_power = true;
                    node_class[i] = SlotClass::SmallSignal;
                    noise_nodes.push(i);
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
            // Only a nonempty set of exclusively non-electrical potentials
            // can dispense with electrical rows. Flow unknowns don't qualify.
            if !electrical.iter().any(|&keep| keep) && !only_non_electrical_terminals {
                return Err(invalid("no electrical rows for charge conservation"));
            }
            let shunts = ground_storage(&jac, &node_class, &charge_offsets, &mut electrical);
            let total = d
                .num_params
                .checked_add(d.num_opvars)
                .ok_or_else(|| invalid("parameter count overflow"))?;
            let mut params = HashMap::new();
            let mut outputs = HashMap::new();
            let mut opvars = Vec::new();
            let mut strings = Vec::new();
            let mut non_real_instance_params = Vec::new();
            for (i, p) in array(d.param_opvar, total, "parameters")?
                .iter()
                .enumerate()
            {
                let par = Parameter {
                    // zams-vams marks public inputs frozen by loop expansion.
                    structural: p.flags & PARA_KIND_MASK == PARA_KIND_MODEL
                        && name(p.description).as_deref() == Ok("zams:structural-loop-bound"),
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
                    // SPICE folds case, so a Verilog-A input R and output r
                    // need independent lookups, including their aliases.
                    if p.flags & PARA_KIND_MASK != PARA_KIND_OPVAR {
                        params.insert(key.to_ascii_lowercase(), par);
                        continue;
                    }
                    outputs.insert(key.to_ascii_lowercase(), par);
                    if alias == 0 {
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
            // Publish distinct pin names so a saved terminal current and a
            // native per-copy output can be requested in the same sample.
            let psp_pins = crate::mos::is_psp103(&model_name)
                && params.contains_key("$mfactor")
                && ["sdint", "ide", "ige", "ise", "ibe"]
                    .iter()
                    .all(|&name| outputs.contains_key(name))
                && crate::mos::PIN_CURRENTS
                    .iter()
                    .all(|&name| !outputs.contains_key(name));
            if psp_pins {
                for name in crate::mos::PIN_CURRENTS {
                    opvars.push(OpvarInfo {
                        name: name.into(),
                        units: Some("A".into()),
                        description: Some("PSP103 terminal current including multiplicity".into()),
                    });
                }
            }
            if crate::arena::opvars::vbic_layout(&model_name, &nodes) {
                for &name in crate::arena::opvars::VBIC {
                    opvars.push(OpvarInfo {
                        name: name.into(),
                        units: None,
                        description: Some("VBIC operating point from OSDI stamps".into()),
                    });
                }
            }
            Ok(Self {
                layout: crate::arena::Layout::new(size, count, d.num_states as usize, jac.len())?,
                name: model_name,
                noise_sources,
                noise_nodes,
                missing_noise_power,
                psp_noise_branch: None,
                spice_rhs_dc: d.load_spice_rhs_dc,
                spice_rhs_tran: d.load_spice_rhs_tran,
                noise: Vec::new(),
                load_noise04: None,
                load_noise_params: None,
                load_noise03: None,
                electrical,
                shunts: shunts.into(),
                non_voltage_potentials,
                reference_nodes,
                implicit_states,
                charge_offsets,
                typed_noise: false,
                nodes,
                node_class,
                flow_residual,
                terminals: d.num_terminals as usize,
                jac,
                pairs,
                params,
                outputs,
                psp_pins,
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
                shared_size_words: shared_size / size_of::<u64>(),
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
                events,
                module_flags: 0,
                accept: None,
            })
        }
    }
}

#[test]
fn switched_flow_noise_cannot_assume_a_current_residual() {
    assert_eq!(FlowResidual::from_units(Some(b"V")), FlowResidual::Voltage);
    assert_eq!(FlowResidual::from_units(Some(b"A")), FlowResidual::Current);
    for units in [Some(b"".as_slice()), None, Some(b"?")] {
        assert_eq!(FlowResidual::from_units(units), FlowResidual::Ambiguous);
    }
}

#[test]
#[ignore = "requires openvaf-r and the matching zams executable on PATH"]
fn switched_noise_matches_four_parallel_copies_or_reports_ambiguous_units() -> io::Result<()> {
    use std::process::{Command, Output};

    let dir = crate::mock::build_dir();
    fs::write(
        dir.join("swres.va"),
        r#"`include "disciplines.vams"
module swres(p,n);
    inout p,n;
    electrical p,n;
    parameter integer form = 1;
    parameter real strength = 1;
    parameter real r = 1k;
    analog begin
        if (form == 1) begin
            V(p,n) <+ r*I(p,n);
            V(p,n) <+ white_noise(strength*4*1.380649e-23*$temperature*r, "a");
        end else begin
            I(p,n) <+ V(p,n)/r;
            I(p,n) <+ white_noise(strength*4*1.380649e-23*$temperature/r, "b");
        end
    end
endmodule
module vres(p,n);
    inout p,n;
    electrical p,n;
    parameter real r = 1k;
    analog begin
        V(p,n) <+ r*I(p,n);
        V(p,n) <+ white_noise(4*1.380649e-23*$temperature*r, "a");
    end
endmodule
module ires(p,n);
    inout p,n;
    electrical p,n;
    parameter real r = 1k;
    analog begin
        I(p,n) <+ V(p,n)/r;
        I(p,n) <+ white_noise(4*1.380649e-23*$temperature/r, "b");
    end
endmodule
"#,
    )?;
    let build = Command::new("openvaf-r")
        .current_dir(&dir)
        .args(["swres.va", "-o", "swres.osdi"])
        .output()?;
    assert!(build.status.success(), "{build:?}");
    let run = |cmd: &str, model: &str, devices: &str| -> io::Result<Output> {
        fs::write(
            dir.join("swres.sp"),
            format!(
                "* resistor\nI1 0 o dc 1u ac 1\n.model rm {model}\n{devices}\n.save v(o)\n.op\n.noise v(o) I1 lin 8 1k 8k\n.end\n"
            ),
        )?;
        let solve = |n| {
            Command::new("zams")
                .current_dir(&dir)
                .args([
                    cmd,
                    "--netlist",
                    "swres.sp",
                    "--osdi",
                    "swres.osdi",
                    "--threads",
                    n,
                ])
                .output()
        };
        let output = solve("1")?;
        for n in ["4", "8"] {
            assert_eq!(output, solve(n)?, "{model}, {devices}, {cmd}, {n} threads");
        }
        Ok(output)
    };
    let column = |output: Output, index: usize| {
        assert!(output.status.success(), "{output:?}");
        String::from_utf8(output.stdout)
            .unwrap()
            .lines()
            .skip(1)
            .map(|line| line.split(',').nth(index).unwrap().parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let single = "N1 o 0 rm m=1";
    let scaled = "N1 o 0 rm m=4";
    let parallel = "N1 o 0 rm\nN2 o 0 rm\nN3 o 0 rm\nN4 o 0 rm";
    let expected = 4. * 1.380649e-23 * 300.15 * 1e3;
    let noise = |model, devices, copies: f64| -> io::Result<_> {
        let psd = column(run("noise", model, devices)?, 1);
        assert_eq!(psd.len(), 8);
        for &p in &psd {
            assert!((p / (expected / copies) - 1.).abs() < 1e-12, "{model}: {p}");
        }
        Ok(psd)
    };
    for model in ["swres form=0", "swres form=1"] {
        for (devices, copies) in [(single, 1.), (scaled, 4.)] {
            let volts = column(run("op", model, devices)?, 0);
            assert_eq!(volts.len(), 1);
            assert!((volts[0] / (1e-3 / copies) - 1.).abs() < 1e-12);
        }
        noise(model, single, 1.)?;
        noise(model, parallel, 4.)?;
        let silent = run("noise", &format!("{model} strength=0"), scaled)?;
        assert_eq!(column(silent, 1), [0.; 8]);
        let rejected = run("noise", model, scaled)?;
        assert_eq!(rejected.status.code(), Some(4));
        assert!(rejected.stdout.is_empty());
        let message = String::from_utf8_lossy(&rejected.stderr);
        assert!(
            message.contains("UnsupportedFeature")
                && message.contains("ambiguous voltage/current residual units for $mfactor"),
            "{message}"
        );
    }
    for model in ["vres", "ires"] {
        let reference = noise(model, parallel, 4.)?;
        let actual = noise(model, scaled, 4.)?;
        for (a, b) in actual.iter().zip(reference) {
            assert!((a / b - 1.).abs() < 1e-12);
        }
    }
    fs::remove_dir_all(dir)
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
    let d = ImageDigest::read(&b"abc"[..]).unwrap();
    assert_eq!(d.file_hash(), 0xba78_16bf_8f01_cfea);
    assert_eq!(
        d.sha256,
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );
}

#[test]
fn receipt_checks_the_entire_stream_including_the_tail() -> io::Result<()> {
    let original = vec![0x5a; 65537];
    let digest = ImageDigest::read(original.as_slice())?;
    let receipt = || Receipt {
        path: PathBuf::new(),
        digest: digest.clone(),
        bytes: original.clone(),
    };
    let mut bytes = original.clone();
    let saved = receipt();
    let allocation = saved.digest.sha256.as_ptr();
    let verified = saved.verify(bytes.as_slice())?;
    assert_eq!(verified.sha256.as_ptr(), allocation);
    assert_eq!(verified.sha256, digest.sha256);
    for offset in [0, 16383, 16384, 32769, 65536] {
        bytes[offset] ^= 1;
        let current = receipt().verify(bytes.as_slice())?;
        assert_eq!(current.sha256, sha256::digest(bytes.as_slice())?);
        assert_ne!(current.sha256, digest.sha256);
        bytes[offset] ^= 1;
    }
    assert!(receipt().verify(&bytes[..65536]).is_err());
    bytes.push(0);
    assert!(receipt().verify(bytes.as_slice()).is_err());
    Ok(())
}

#[test]
#[cfg(target_os = "linux")]
fn checked_image_is_immutable_across_source_replacement() -> io::Result<()> {
    use std::io::Write;
    let dir = crate::mock::build_dir();
    let path = dir.join("model.osdi");
    fs::write(&path, b"verified")?;
    let mut image = SealedImage::copy(&path)?;
    fs::write(&path, b"replaced")?;
    assert!(image.file.as_mut().unwrap().write_all(b"changed").is_err());
    assert_eq!(fs::read(&image.path)?, b"verified");
    assert_ne!(fs::read(&path)?, fs::read(&image.path)?);
    fs::remove_dir_all(dir)
}

#[test]
fn checked_load_rejects_changed_receipt_before_dlopen_and_live_reuse() -> io::Result<()> {
    use std::io::{Seek, Write};
    let dir = crate::mock::build_dir();
    crate::mock::compile(&dir, "mock_mos4.c", "mos4", &[], true);
    let path = dir.join("mos4.osdi");
    let mut file = File::options().append(true).open(&path)?;
    file.write_all(b"A")?;
    let modified = file.metadata()?.modified()?;
    drop(file);
    let first = OsdiLibrary::file_sha256(&path)?;
    let mut file = File::options().write(true).open(&path)?;
    file.seek(io::SeekFrom::End(-1))?;
    file.write_all(b"B")?;
    file.set_modified(modified)?;
    drop(file);
    let second = sha256::digest(File::open(&path)?)?;
    assert_ne!(first, second);
    // SAFETY: the native fixture is unchanged except for a trailer byte.
    let load = |expected: &str| unsafe { OsdiLibrary::load_with_sha256(&path, expected) };
    let rejected = || {
        assert!(matches!(
            load(&first),
            Err(OsdiError::LoadFailed(msg)) if msg.contains("SHA-256 mismatch")
        ))
    };
    rejected();
    let lib = load(&second).unwrap();
    assert_eq!(lib.sha256(), Some(second.as_str()));
    #[cfg(target_os = "linux")]
    assert_eq!(sha256::digest(File::open(&lib._image.path)?)?, second);
    rejected();
    assert!(Arc::ptr_eq(&lib, &load(&second).unwrap()));
    drop(lib);
    fs::remove_dir_all(dir)
}

#[cfg(target_os = "linux")]
#[test]
fn memfd_retries_without_exec_only_on_einval() {
    for (errno, expected) in [(22, &[0x13, 0x03][..]), (13, &[0x13][..])] {
        let mut attempts = Vec::new();
        let result = SealedImage::create_memfd(|flags| {
            attempts.push(flags);
            Err(io::Error::from_raw_os_error(errno))
        });
        assert_eq!(attempts, expected);
        assert_eq!(result.unwrap_err().raw_os_error(), Some(errno));
    }
}

#[cfg(target_os = "linux")]
#[test]
fn batch_symbol_from_a_dependency_is_ignored() {
    use crate::mock;

    let dir = mock::build_dir();
    fs::write(
        dir.join("markers.h"),
        "#include <stdint.h>
         const uint32_t ZAMS_OSDI_EXPLICIT_RESIDUALS = 0;
         const uint32_t ZAMS_OSDI_TIME_INDEPENDENT_CHARGE = 1;
         const uint32_t ZAMS_OSDI_TIME_INDEPENDENT_STAMP = 1;
         const uint32_t ZAMS_OSDI_STATELESS_INSTANCE = 2;",
    )
    .unwrap();
    mock::compile(
        &dir,
        "mock_mos4.c",
        "provider",
        &["-Wl,-Bsymbolic", "-include", "markers.h"],
        true,
    );
    let provider = dir.join("provider.osdi");
    mock::compile(
        &dir,
        "mock_resistor.c",
        "consumer",
        &["-Wl,--no-as-needed", provider.to_str().unwrap()],
        true,
    );
    // SAFETY: both are trusted fixtures. Only the provider owns a V1 callback.
    let lib = unsafe { OsdiLibrary::load(dir.join("consumer.osdi")) }.unwrap();
    assert_eq!(lib.models[0].name, "resistor");
    // Verify the dynamic linker really found the dependency's export.
    // SAFETY: The live provider fixture exports this exact batch function signature.
    let symbol = unsafe {
        lib._library
            .get::<Option<EvalBatch>>(b"ZAMS_OSDI_EVAL_BATCH_V1")
    };
    assert!(symbol.unwrap().is_some());
    assert!(lib.eval_batch.is_none());
    assert!(!lib.explicit_residuals);
    assert!(!lib.time_independent_charge);
    assert!(!lib.time_independent_stamp);
    assert!(!lib.stateless_instance);

    // The same markers opt in only the image that defines them.
    // SAFETY: This is the same trusted provider fixture linked into the consumer above.
    let owner = unsafe { OsdiLibrary::load(provider) }.unwrap();
    assert!(owner.explicit_residuals);
    assert!(owner.time_independent_charge);
    assert!(owner.time_independent_stamp);
    assert!(owner.stateless_instance);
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

#[test]
fn electrical_thermal_overrides_require_the_descriptor_and_port() {
    assert!(thermal_override("hicumL0va", 5, 4, "tnode"));
    assert!(!thermal_override("hicumL0va", 5, 3, "tnode"));
    assert!(!thermal_override("hicumL0va", 5, 4, "s"));
    assert!(thermal_override("hicumL2va", 5, 4, "tnode"));
    assert!(thermal_override("vbic13_4t", 4, 7, "dt"));
    assert!(thermal_override("vbic13_5t", 5, 4, "dt"));
    assert!(thermal_override("VBiC", 4, 4, "dt"));
    assert!(thermal_override("vbic", 5, 4, "dt"));
    assert!(!thermal_override("vbic", 5, 5, "dt"));
    assert!(!thermal_override("vbic13_5t", 4, 4, "dt"));
    assert!(!thermal_override("vbic_other", 4, 4, "dt"));
    assert!(!thermal_override("vbic13_4t", 4, 3, "dt"));
    assert!(!thermal_override("hicumL2va", 4, 3, "tnode"));
    assert!(!thermal_override("mos", 5, 4, "dt"));
}
