//! In-memory and optional disk certificates contain only the numerical classification. Native storage,
//! snapshot owners and caller-declared common-mode symmetries belong to each arena.
use super::*;
use crate::library::sha256;
use std::cell::RefCell;
use std::collections::VecDeque;
use std::fs::{self, File};
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicU64, Ordering};

#[derive(PartialEq, Eq, Hash)]
enum NonReal {
    Int(i32),
    String(Option<CString>),
}

#[derive(Default, PartialEq, Eq)]
struct Class {
    entity_seed: u32,
    library_sha256: String,
    // Share only the canonical inputs, never the native model. Equality
    // checks the whole card even if two map hashes collide.
    card: ModelKey,
    non_real_instance_params: Vec<(u32, Option<Value>, NonReal)>,
    real_instance_settings: Vec<(u32, u64)>,
    num_connected_terminals: usize,
    node_mapping: Vec<u32>,
    collapse_bits: Vec<u8>,
    num_states: usize,
    temperature: u64,
}

// Most worker draws differ only in the real instance overrides. Index
// those directly and leave the complete card, wiring and library identity
// to Eq. For default instances distribute the model cards instead.
impl std::hash::Hash for Class {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        self.entity_seed.hash(state);
        self.temperature.hash(state);
        if self.real_instance_settings.is_empty() {
            self.card.hash(state);
            self.non_real_instance_params.hash(state);
        } else {
            self.real_instance_settings.hash(state);
        }
    }
}

const MAX_CERTIFICATES: usize = 1024;

/// Successful full qualifications shared by deck builders and their worker forks.
/// At capacity, admitting a new class evicts the oldest certificate.
///
/// By default, reuse across processes in [InstanceBuilder::setup_cached] uses
/// `ZAMS_OSDI_CACHE_DIR`, falling back to `$ZAMS_CACHE_DIR/qual` only if unset.
/// An empty override or absent/empty fallback disables disk caching.
/// Use a private, trusted directory. Checksums detect corruption, not forgery.
/// Disk failures fall back to ordinary qualification.
pub struct QualificationCache {
    entries: Mutex<Certificates>,
    directory: Option<PathBuf>,
}

impl Default for QualificationCache {
    fn default() -> Self {
        let directory = match std::env::var_os("ZAMS_OSDI_CACHE_DIR") {
            Some(path) => (!path.is_empty()).then(|| PathBuf::from(path)),
            None => std::env::var_os("ZAMS_CACHE_DIR")
                .filter(|root| !root.is_empty())
                .map(|root| PathBuf::from(root).join("qual")),
        };
        Self {
            directory,
            entries: Mutex::default(),
        }
    }
}

#[derive(Default)]
struct Certificates {
    reports: HashMap<Arc<Class>, Arc<PurityReport>>,
    order: VecDeque<Arc<Class>>,
}

// Worker threads build many independent arenas serially. Reuse only scratch
// capacity across witnesses. Each capture replaces all values and pointer holes.
#[derive(Default)]
struct WitnessScratch {
    entry: StateImage,
    evaluated: StateImage,
    bias: Vec<f64>,
    stamp: Vec<u64>,
    charge_rows: Vec<qualification::ChargeRow>,
}

#[derive(Default)]
struct Lookup {
    class: Class,
    order: Vec<usize>,
    // Private to this thread. Reuse the normalized card only while the
    // same immutable model owns it. Never publish this handle in a report.
    model: Weak<OsdiModel>,
}

// Borrow in place instead of moving the class and both state images in and
// out of TLS for every worker instance. Nested setup gets private scratch.
thread_local! {
    static LOOKUP_CLASS: RefCell<Lookup> = Default::default();
    static WITNESS: RefCell<WitnessScratch> = Default::default();
}

// Increment when probe inputs, class equivalence rules or record encoding change.
const CERTIFICATION_SCHEMA: &[u8] = b"ZAMS-OSDI-QUAL\x0e";

// Fixed-width little-endian integers, length-prefixed sequences, tagged values.
// No pointer widths, randomized hashers, Debug formatting or decimal rounding.
#[derive(Default)]
struct Encoding(Vec<u8>);

impl Encoding {
    fn count(&mut self, n: usize) {
        self.0.extend((n as u64).to_le_bytes());
    }

    fn bytes(&mut self, bytes: &[u8]) {
        self.count(bytes.len());
        self.0.extend_from_slice(bytes);
    }

    fn value(&mut self, value: Option<&Value>) {
        match value {
            None => self.0.push(0),
            Some(Value::Real(bits)) => {
                self.0.push(1);
                self.0.extend(bits.to_le_bytes());
            }
            Some(Value::Int(i)) => {
                self.0.push(2);
                self.0.extend(i.to_le_bytes());
            }
            Some(Value::String(s)) => {
                self.0.push(3);
                self.bytes(s.as_bytes());
            }
        }
    }

    fn model(&mut self, key: &ModelKey) {
        self.count(key.descriptor);
        self.0.extend(key.tnom.to_le_bytes());
        self.0.extend(key.gmin.to_le_bytes());
        self.0.extend(key.tolerances.reltol.to_le_bytes());
        self.0.extend(key.tolerances.abstol.to_le_bytes());
        self.0.extend(key.tolerances.vntol.to_le_bytes());
        self.0.extend(key.tolerances.epsmin.to_le_bytes());
        self.0.extend(key.tolerances.ini_lim.to_le_bytes());
        self.0.extend(crate::SIMULATOR_VERSION.to_le_bytes());
        self.0.extend(1_f64.to_le_bytes()); // setup sourceScaleFactor
        self.count(key.settings.len());
        for (id, value) in &key.settings {
            self.0.extend(id.to_le_bytes());
            self.value(Some(value));
        }
    }

    fn instance(&mut self, class: &Class) {
        self.0.extend(class.entity_seed.to_le_bytes());
        self.0.extend(class.temperature.to_le_bytes());
        self.count(class.num_connected_terminals);
        self.count(class.num_states);
        self.count(class.node_mapping.len());
        for node in &class.node_mapping {
            self.0.extend(node.to_le_bytes());
        }
        self.bytes(&class.collapse_bits);
        self.count(class.real_instance_settings.len());
        for (id, bits) in &class.real_instance_settings {
            self.0.extend(id.to_le_bytes());
            self.0.extend(bits.to_le_bytes());
        }
        self.count(class.non_real_instance_params.len());
        for (id, given, resolved) in &class.non_real_instance_params {
            self.0.extend(id.to_le_bytes());
            self.value(given.as_ref());
            match resolved {
                NonReal::Int(i) => {
                    self.0.push(1);
                    self.0.extend(i.to_le_bytes());
                }
                NonReal::String(None) => self.0.push(2),
                NonReal::String(Some(s)) => {
                    self.0.push(3);
                    self.bytes(s.as_bytes());
                }
            }
        }
    }
}

struct DiskRecord {
    path: PathBuf,
    header: Vec<u8>,
    num_states: usize,
}

impl DiskRecord {
    fn new(dir: &Path, arena: &OsdiArena, class: &Class) -> Option<Self> {
        let lib = &arena.lib;
        let mut key = Encoding::default();
        key.0.extend(CERTIFICATION_SCHEMA);
        key.0.extend(class.library_sha256.as_bytes());
        key.0.push(match lib.version() {
            crate::AbiVersion::V0_3 => 3,
            crate::AbiVersion::V0_4 => 4,
            crate::AbiVersion::V0_5 => 5,
        });
        key.count(lib.descriptor_stride);
        if lib.version() == crate::AbiVersion::V0_5 {
            // Earlier 0.5 certificates could mark event-latched state as memoryless.
            key.0.push(2);
        }
        let mut header = key.0.clone();
        let model = arena.model();
        key.bytes(model.name.as_bytes());
        key.count(model.inst_bytes);
        key.count(model.model_bytes);
        key.model(&class.card);
        key.instance(class);
        let digest = sha256::digest(&key.0[..]).ok()?;
        header.extend(digest.as_bytes());
        Some(Self {
            path: dir.join(format!("{digest}.qual")),
            header,
            num_states: class.num_states,
        })
    }

    fn read(&self) -> Option<PurityReport> {
        // Limit reads even for malformed files. The checksum covers the
        // expected image, ABI, schema, exact configuration and report.
        let size = self.header.len() + 8 + 8 + 64;
        let mut bytes = Vec::with_capacity(size + 1);
        let meta = self.path.symlink_metadata().ok()?;
        if !meta.is_file() || meta.len() != size as u64 {
            return None;
        }
        File::open(&self.path)
            .ok()?
            .take((size + 1) as u64)
            .read_to_end(&mut bytes)
            .ok()?;
        if bytes.len() != size || !bytes.starts_with(&self.header) {
            return None;
        }
        let (body, checksum) = bytes.split_at(size - 64);
        if sha256::digest(body).ok()?.as_bytes() != checksum {
            return None;
        }
        let (flags, bits) = body[self.header.len()..].split_at(8);
        let max_col_sum = f64::from_le_bytes(bits.try_into().ok()?);
        if flags.iter().any(|&v| v > 1)
            || !max_col_sum.is_finite()
            || max_col_sum.is_sign_negative()
        {
            return None;
        }
        let flags: [u8; 8] = flags.try_into().ok()?;
        let [
            time_independent,
            repeatable,
            bias_independent,
            unlimited_pure,
            snapshot_replays,
            limiter_replays,
            charge_conserved,
            unlimited_memoryless,
        ] = flags.map(|b| b != 0);
        if !snapshot_replays || !charge_conserved {
            return None;
        }
        Some(PurityReport {
            purity: crate::Purity::from_checks(
                time_independent,
                repeatable,
                bias_independent,
                snapshot_replays,
                limiter_replays,
            ),
            num_states: self.num_states,
            gauge_slots: Vec::new(),
            time_independent,
            repeatable,
            bias_independent,
            unlimited_pure,
            snapshot_replays,
            limiter_replays,
            charge_conserved,
            unlimited_memoryless,
            max_col_sum,
        })
    }

    fn publish(mut self, report: &PurityReport, mut temp: TempFile) -> io::Result<()> {
        self.header.extend(
            [
                report.time_independent,
                report.repeatable,
                report.bias_independent,
                report.unlimited_pure,
                report.snapshot_replays,
                report.limiter_replays,
                report.charge_conserved,
                report.unlimited_memoryless,
            ]
            .map(u8::from),
        );
        self.header.extend(report.max_col_sum.to_le_bytes());
        let checksum = sha256::digest(&self.header[..])?;
        self.header.extend(checksum.as_bytes());
        temp.file.write_all(&self.header)?;
        // Close the writer before replacing the destination on Windows.
        drop(temp.file);
        fs::rename(&temp.path.0, self.path)
    }
}

// A successful create also establishes that this process can write here
// (including on read-only mounts and with ACLs). Never use a read-only hit.
struct TempFile {
    file: File,
    path: TempPath,
}

// The path guard runs after the file is closed, including on write errors.
struct TempPath(PathBuf);

impl TempFile {
    fn create(dir: &Path) -> Option<Self> {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        fs::create_dir_all(dir).ok()?;
        if dir.metadata().ok()?.permissions().readonly() {
            return None;
        }
        let id = NEXT.fetch_add(1, Ordering::Relaxed);
        let path = dir.join(format!(".{}-{id}.tmp", std::process::id()));
        let file = File::create_new(&path).ok()?;
        Some(Self {
            file,
            path: TempPath(path),
        })
    }
}

impl Drop for TempPath {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}

impl QualificationCache {
    /// Number of distinct in-memory qualification reports retained for reuse.
    pub fn report_count(&self) -> usize {
        self.entries.lock().unwrap().reports.len()
    }

    /// Share successful qualifications in a trusted, writable directory.
    pub fn with_disk_cache(directory: impl Into<PathBuf>) -> Self {
        Self {
            directory: Some(directory.into()),
            entries: Mutex::default(),
        }
    }

    pub(super) fn certify(&self, arena: &mut OsdiArena) -> Result<Arc<PurityReport>> {
        // Keep the lookup buffers on a hit. Only a newly published certificate
        // takes ownership of them, and each arena still supplies its own values.
        LOOKUP_CLASS.with(|slot| match slot.try_borrow_mut() {
            Ok(mut lookup) => self.certify_arena(arena, &mut lookup),
            Err(_) => self.certify_arena(arena, &mut Lookup::default()),
        })
    }

    fn certify_arena(
        &self,
        arena: &mut OsdiArena,
        lookup: &mut Lookup,
    ) -> Result<Arc<PurityReport>> {
        let cacheable = arena.qualification_class(lookup)?;
        let class = &mut lookup.class;
        // Apply the same transient stamp and replay checks on first use and reuse.
        let max = arena.qualification_witness()?;
        if cacheable && let Some(hit) = self.entries.lock().unwrap().reports.get(&*class).cloned() {
            return Ok(Self::with_witness(hit, max));
        }

        // Publishing a miss may move the class out of scratch.
        lookup.model = Weak::new();
        self.qualify_miss(arena, class, cacheable, max)
    }

    fn qualify_miss(
        &self,
        arena: &mut OsdiArena,
        class: &mut Class,
        cacheable: bool,
        max: f64,
    ) -> Result<Arc<PurityReport>> {
        // No native callbacks or filesystem operations under the sweep lock.
        let disk = self
            .directory
            .as_deref()
            .filter(|_| cacheable)
            .and_then(|dir| Some((DiskRecord::new(dir, arena, class)?, TempFile::create(dir)?)));
        let report = if let Some(hit) = disk.as_ref().and_then(|(record, _)| record.read()) {
            hit
        } else {
            let report = arena.full_report()?;
            report.require_charge_conservation()?;
            if !report.snapshot_replays {
                return Err(invalid("OSDI instance cannot replay a snapshot"));
            }
            if let Some((record, temp)) = disk {
                let _ = record.publish(&report, temp);
            }
            report
        };
        let report = Arc::new(report);
        if cacheable {
            let mut entries = self.entries.lock().unwrap();
            if !entries.reports.contains_key(&*class) {
                if entries.order.len() == MAX_CERTIFICATES {
                    let oldest = entries.order.pop_front().unwrap();
                    entries.reports.remove(&oldest);
                }
                let key = Arc::new(std::mem::take(class));
                entries.order.push_back(key.clone());
                entries.reports.insert(key, report.clone());
            }
        }
        Ok(Self::with_witness(report, max))
    }

    // Both caches own only the full probe. The witness maximum belongs to
    // this arena, even when it is the first arena to populate the class.
    fn with_witness(mut report: Arc<PurityReport>, max: f64) -> Arc<PurityReport> {
        let combined = report.max_col_sum.max(max);
        if combined.to_bits() != report.max_col_sum.to_bits() {
            Arc::make_mut(&mut report).max_col_sum = combined;
        }
        report
    }
}

impl OsdiArena {
    pub(super) fn qualification_witness(&mut self) -> Result<f64> {
        self.with_probe(|arena| {
            WITNESS.with(|slot| match slot.try_borrow_mut() {
                Ok(mut scratch) => arena.witness(&mut scratch),
                Err(_) => arena.witness(&mut WitnessScratch::default()),
            })
        })
    }

    fn qualification_class(&mut self, lookup: &mut Lookup) -> Result<bool> {
        let class = &mut lookup.class;
        // No possible nonzero bias, or a non-scalar/unknown discrete input
        // we cannot represent exactly: qualify the individual instance.
        let Some(library_sha256) = self.lib.sha256() else {
            return Ok(false);
        };
        if self.active_nodes() == 0 {
            return Ok(false);
        }
        class.entity_seed = self.qualification_seed();
        class.library_sha256.clear();
        class.library_sha256.push_str(library_sha256);
        class.non_real_instance_params.clear();
        for index in 0..self.model().non_real_instance_params.len() {
            let p = self.model().non_real_instance_params[index];
            if p.len != 0 {
                return Ok(false);
            }
            let slot = self.access(p, ParamScope::Instance, false)?;
            let value = match p.flags & PARA_TY_MASK {
                // SAFETY: access validated the scalar slot and the descriptor specifies an
                // initialized integer.
                PARA_TY_INT => NonReal::Int(unsafe { slot.cast::<i32>().read() }),
                PARA_TY_STR => {
                    // SAFETY: access checked alignment of this initialized scalar string slot.
                    let ptr = unsafe { slot.cast::<*const c_char>().read() };
                    NonReal::String(
                        // SAFETY: A non-null string belongs to the live instance and is NUL
                        // terminated under the DSO contract.
                        (!ptr.is_null()).then(|| unsafe { CStr::from_ptr(ptr) }.to_owned()),
                    )
                }
                _ => return Ok(false),
            };
            let given = self
                .settings
                .iter()
                .rev()
                .find(|s| s.param.id == p.id)
                .map(|s| s.value.clone());
            class.non_real_instance_params.push((p.id, given, value));
        }
        // In the pinned PSP103VA source DELVTO is an additive offset to
        // VFB_T (PSP103_scaling / PSP103_macrodefs). It selects neither
        // topology nor callback implementations. Share its threshold-offset
        // class only for small mismatch draws on this specific model image.
        // Other descriptors can branch on any real input, even one named DELVTO.
        let m = self.model();
        let threshold_shift = self
            .lib
            .is_pinned_psp103(&m.name)
            .then(|| m.params.get("delvto").map(|p| p.id))
            .flatten();
        class.real_instance_settings.clear();
        class
            .real_instance_settings
            .extend(self.settings.iter().filter_map(|s| match s.value {
                Value::Real(bits)
                    if Some(s.param.id) == threshold_shift
                        && f64::from_bits(bits).abs() <= 0.05 =>
                {
                    Some((s.param.id, 0))
                }
                Value::Real(bits) => Some((s.param.id, bits)),
                _ => None,
            }));
        if lookup.model.as_ptr() != Arc::as_ptr(&self.configured_model) {
            class.card.normalize(
                self.id as usize,
                self.tnom,
                self.gmin,
                self.configured_model.tolerances,
                &self.configured_model.settings,
                &mut lookup.order,
            );
            lookup.model = Arc::downgrade(&self.configured_model);
        }
        class.num_connected_terminals = self.scatter.terminals.len();
        class.node_mapping.clone_from(&self.scatter.node_mapping);
        class.collapse_bits.clone_from(&self.scatter.collapse_bits);
        class.num_states = self.num_states();
        class.temperature = self.temperature.to_bits();
        Ok(true)
    }

    fn witness(&mut self, scratch: &mut WitnessScratch) -> Result<f64> {
        crate::purity::retry_nonfinite(self.witness_at(scratch, 0.75), |factor| {
            self.witness_at(scratch, 0.75 * factor)
        })
    }

    fn witness_at(&mut self, scratch: &mut WitnessScratch, scale: f64) -> Result<f64> {
        let WitnessScratch {
            bias,
            entry,
            evaluated,
            stamp,
            charge_rows,
        } = scratch;
        bias.clear();
        bias.resize(self.active_nodes(), 0.);
        self.drive_probe(bias, scale);
        self.capture(entry);
        let result = (|| {
            let time = 1e-9;
            let out = self.eval_newton_with_gmin(bias, time, ANALYSIS_TRAN, self.gmin)?;
            let (ok, max_col_sum) = crate::purity::conservation(out.scatter, out.jq, 1e-9);
            // The two residuals, limiter scratch and both Jacobians are a
            // single initialized prefix. Check replay in the same bit order,
            // including the discarded ground row and both signed zeros.
            stamp.clear();
            for values in self.witness_values() {
                stamp.extend(values.iter().map(|v| v.to_bits()));
            }
            self.check_probe_stamp()?;
            // As in the full probe, distinguish an undefined default stamp
            // from a finite charge imbalance.
            if !ok {
                return Err(OsdiError::ChargeNotConserved { max_col_sum });
            }
            self.check_total_charge(charge_rows)?;

            // Replay the evaluated snapshot through the native loaders. This
            // exercises pointer rebinding and the actual stamp with one eval.
            self.capture(evaluated);
            self.restore_image(entry);
            self.restore_image(evaluated);
            self.load_dae_stamp(time, ANALYSIS_TRAN, EvalMode::Newton)?;
            let mut saved = stamp.as_slice();
            for values in self.witness_values() {
                let (expected, rest) = saved.split_at(values.len());
                if !values
                    .iter()
                    .map(|v| v.to_bits())
                    .eq(expected.iter().copied())
                {
                    return Err(invalid("transient qualification snapshot replay mismatch"));
                }
                saved = rest;
            }
            Ok(max_col_sum)
        })();
        self.restore_image(entry);
        result
    }

    pub(crate) fn check_probe_stamp(&self) -> Result<()> {
        if self
            .witness_values()
            .into_iter()
            .flatten()
            .all(|v| v.is_finite())
        {
            Ok(())
        } else {
            Err(self.nonfinite_stamp("nonfinite transient or DC qualification probe"))
        }
    }

    fn witness_values(&self) -> [&[f64]; 3] {
        // Include the loader's discarded ground row and next-state values.
        [
            self.storage.values(self.stamp_buffer(EvalMode::Newton)),
            self.state_values(),
            self.storage.values(self.prev_solve()),
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arena::setup_tests::load_mos4;
    use crate::mock;

    fn fixture() -> PathBuf {
        let dir = mock::build_dir();
        mock::compile(&dir, "mock_mos4.c", "mos4", &[], true);
        dir
    }

    // Every call starts with a fresh memory cache and fresh native storage.
    fn build(lib: &Arc<OsdiLibrary>, dir: &Path, width: f64, reverse: bool) -> OsdiArena {
        let mut b = lib.instance("mos4").unwrap();
        let mut inputs = [("w", width), ("l", 1e-6)];
        if reverse {
            b.set_real_param(ParamScope::Model, "w", 42.).unwrap();
            inputs.reverse();
        }
        for (name, value) in inputs {
            b.set_real_param(ParamScope::Model, name, value).unwrap();
        }
        b.setup_cached(
            300.,
            &[0, 1, GROUND, GROUND],
            2,
            300.15,
            1e-12,
            &QualificationCache::with_disk_cache(dir),
        )
        .unwrap()
    }

    #[test]
    fn verified_hit_uses_one_eval_and_canonical_model_inputs() {
        let dir = fixture();
        let lib = load_mos4(&dir);
        let cache = dir.join("cache");
        let mut cold = build(&lib, &cache, 1e-6, false);
        let mut warm = build(&lib, &cache, 1e-6, true);
        assert!(cold.last_issued_epoch > 1);
        assert_eq!(warm.last_issued_epoch, 1);
        assert_eq!(cold.purity_report(), warm.purity_report());
        let stamp = |arena: &mut OsdiArena| {
            mock::fingerprint(
                arena
                    .eval(&[0.8, 0.9], 1e-9, ANALYSIS_TRAN | ENABLE_LIM)
                    .unwrap(),
            )
        };
        assert_eq!(stamp(&mut cold), stamp(&mut warm));
        assert!(build(&lib, &cache, 1e-6_f64.next_up(), false).last_issued_epoch > 1);
    }

    #[test]
    fn disk_qualification_distinguishes_reltol_by_one_ulp() {
        let dir = fixture();
        let lib = load_mos4(&dir);
        let setup = |rel| {
            let mut builder = lib.instance("mos4").unwrap();
            builder.set_newton_tolerances(rel, 1e-12, 1e-6).unwrap();
            let cache = QualificationCache::with_disk_cache(dir.join("cache"));
            builder
                .setup_cached(300., &[0, 1, GROUND, GROUND], 2, 300.15, 1e-12, &cache)
                .unwrap()
                .last_issued_epoch
        };
        let rel = 1e-4_f64;
        assert!(setup(rel) > 1);
        assert!(setup(rel.next_up()) > 1);
        assert_eq!(setup(rel), 1);
        assert_eq!(setup(rel.next_up()), 1);
    }

    #[test]
    fn certificates_distinguish_each_absolute_tolerance_by_one_ulp() {
        let dir = fixture();
        let lib = load_mos4(&dir);
        let path = dir.join("cache");
        let cache = QualificationCache::with_disk_cache(&path);
        let setup = |cache: &QualificationCache, abstol, vntol| {
            let mut b = lib.instance("mos4").unwrap();
            b.set_sim_tolerances(abstol, vntol).unwrap();
            b.setup_cached(300., &[0, 1, GROUND, GROUND], 2, 300.15, 1e-12, cache)
                .unwrap()
        };
        let (a, v) = (1e-12_f64, 1e-6_f64);
        let original = setup(&cache, a, v);
        assert!(original.last_issued_epoch > 1);
        for (abstol, vntol) in [(a.next_up(), v), (a, v.next_up())] {
            let changed = setup(&cache, abstol, vntol);
            assert!(!Arc::ptr_eq(
                original.configured_model(),
                changed.configured_model()
            ));
            assert!(changed.last_issued_epoch > 1);
            let disk = QualificationCache::with_disk_cache(&path);
            assert_eq!(setup(&disk, abstol, vntol).last_issued_epoch, 1);
        }
        assert_eq!(setup(&cache, a, v).last_issued_epoch, 1);
    }

    #[test]
    fn first_witness_maximum_stays_out_of_both_caches() {
        let dir = fixture();
        let lib = load_mos4(&dir);
        let cache_dir = dir.join("cache");
        let cache = QualificationCache::with_disk_cache(&cache_dir);
        let pins = &[0, 1, GROUND, GROUND];
        let mut arena = lib.instance("mos4").unwrap().setup(300., pins, 2).unwrap();
        let raw = arena.purity_report().max_col_sum;
        let mut lookup = Lookup::default();
        assert!(arena.qualification_class(&mut lookup).unwrap());
        // Model the first member of a shared class with a larger witness.
        let large = raw.next_up();
        let first = cache
            .qualify_miss(&mut arena, &mut lookup.class, true, large)
            .unwrap();
        assert_eq!(first.max_col_sum.to_bits(), large.to_bits());
        for cache in [&cache, &QualificationCache::with_disk_cache(cache_dir)] {
            let next = lib
                .instance("mos4")
                .unwrap()
                .setup_cached(300., pins, 2, 300.15, 1e-12, cache)
                .unwrap();
            assert_eq!(next.last_issued_epoch, 1);
            assert_eq!(next.purity_report().max_col_sum.to_bits(), raw.to_bits());
        }
    }

    #[test]
    fn loader_seeds_and_reuses_default_model_certificate() {
        // Configure the environment before process start, isolated from all
        // other unit tests. All children must see the same bytes, including
        // any timestamps the linker embeds in the image.
        const CHILD: &str = "ZAMS_TEST_DEFAULT_QUALIFICATION";
        if let Some(dir) = std::env::var_os(CHILD) {
            let cache = QualificationCache::default();
            let expected = std::env::var_os("ZAMS_TEST_EXPECT_DISK").map(PathBuf::from);
            assert_eq!(cache.directory, expected);
            let cached = expected.as_deref().is_some_and(Path::exists);
            let lib = load_mos4(Path::new(&dir));
            // Only the first configured instance may seed the disk cache.
            assert_eq!(expected.as_deref().is_some_and(Path::exists), cached);
            let arena = lib
                .instance("mos4")
                .unwrap()
                .setup_cached(300.15, &[0, 1, 2, 3], 4, 300.15, 1e-12, &cache)
                .unwrap();
            if cached {
                assert_eq!(arena.last_issued_epoch, 1);
            } else {
                assert!(arena.last_issued_epoch > 1);
            }
            return;
        }
        let dir = fixture();
        let root = mock::build_dir();
        let cache = root.join("override");
        let run = |osdi: Option<&Path>, general: Option<&Path>, expected: Option<&Path>| {
            let mut child = std::process::Command::new(std::env::current_exe().unwrap());
            child
                .args(["--exact", std::thread::current().name().unwrap()])
                .env(CHILD, &dir);
            for (name, value) in [
                ("ZAMS_OSDI_CACHE_DIR", osdi),
                ("ZAMS_CACHE_DIR", general),
                ("ZAMS_TEST_EXPECT_DISK", expected),
            ] {
                child.env_remove(name);
                if let Some(path) = value {
                    child.env(name, path);
                }
            }
            let output = child.output().unwrap();
            assert!(output.status.success(), "{output:?}");
        };
        run(None, None, None);
        run(None, Some(Path::new("")), None);
        run(Some(Path::new("")), Some(&root), None);
        assert_eq!(fs::read_dir(&root).unwrap().count(), 0);
        let reuse = |osdi, expected: &Path| {
            run(osdi, Some(&root), Some(expected));
            let paths = fs::read_dir(expected)
                .unwrap()
                .collect::<io::Result<Vec<_>>>()
                .unwrap();
            assert_eq!(paths.len(), 1);
            paths[0].metadata().unwrap().modified().unwrap()
        };
        assert_eq!(reuse(Some(&cache), &cache), reuse(Some(&cache), &cache));
        let fallback = root.join("qual");
        assert!(!fallback.exists());
        assert_eq!(reuse(None, &fallback), reuse(None, &fallback));
    }

    #[test]
    fn native_paths_preserve_spaces_and_unicode() {
        let dir = fixture();
        let nested = dir.join("model Δ 01");
        fs::create_dir(&nested).unwrap();
        let image = nested.join("mos4.osdi");
        fs::rename(dir.join("mos4.osdi"), &image).unwrap();
        let digest = OsdiLibrary::file_sha256(&image).unwrap();
        let lib = load_mos4(&nested);
        assert_eq!(lib.sha256(), Some(digest.as_str()));
        assert_eq!(lib.file_hash(), u64::from_str_radix(&digest[..16], 16).ok());
        assert!(Arc::ptr_eq(&lib, &load_mos4(&nested.join("."))));
        drop(lib);
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn concurrent_loads_share_one_live_image_and_replacement_invalidates_disk() {
        let dir = fixture();
        let path = dir.join("mos4.osdi");
        let before = OsdiLibrary::file_sha256(&path).unwrap();
        let cache = dir.join("cache");
        let libs = std::thread::scope(|scope| {
            let jobs: Vec<_> = (0..20).map(|_| scope.spawn(|| load_mos4(&dir))).collect();
            jobs.into_iter()
                .map(|job| job.join().unwrap())
                .collect::<Vec<_>>()
        });
        let lib = &libs[0];
        assert!(libs.iter().all(|other| Arc::ptr_eq(lib, other)));
        assert!(Arc::ptr_eq(lib, &load_mos4(&dir.join("."))));
        assert_eq!(lib.sha256(), Some(before.as_str()));
        assert!(build(lib, &cache, 1e-6, false).last_issued_epoch > 1);
        // Unix permits replacing a mapped image with a new inode.
        #[cfg(unix)]
        {
            let rebuilt = dir.join("rebuilt.osdi");
            fs::copy(&path, &rebuilt).unwrap();
            fs::rename(&rebuilt, &path).unwrap();
        }
        assert!(Arc::ptr_eq(lib, &load_mos4(&dir)));
        let weak = Arc::downgrade(lib);
        drop(libs);
        assert!(weak.upgrade().is_none());
        // Keep the ABI and card identical, change only the image bytes.
        let mut bytes = fs::read(&path).unwrap();
        bytes.push(0);
        fs::write(&path, bytes).unwrap();
        let new = load_mos4(&dir);
        assert_ne!(new.sha256(), Some(before.as_str()));
        assert!(build(&new, &cache, 1e-6, false).last_issued_epoch > 1);
        assert_eq!(build(&new, &cache, 1e-6, false).last_issued_epoch, 1);
        assert_eq!(fs::read_dir(cache).unwrap().count(), 2);
    }

    fn overwrite_preserving_stamp(path: &Path, offset: u64, bytes: &[u8]) {
        use std::io::{Seek, SeekFrom};
        // Never truncate a mapped image. Only the test trailer is changed.
        let before = path.metadata().unwrap();
        let mut file = File::options().write(true).open(path).unwrap();
        file.seek(SeekFrom::Start(offset)).unwrap();
        file.write_all(bytes).unwrap();
        file.set_modified(before.modified().unwrap()).unwrap();
        drop(file);
        let after = path.metadata().unwrap();
        assert_eq!(before.len(), after.len());
        assert_eq!(before.modified().unwrap(), after.modified().unwrap());
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            assert_eq!(before.ino(), after.ino());
        }
    }

    #[test]
    fn same_length_restored_mtime_image_cannot_reuse_live_or_cached_identity() {
        let dir = fixture();
        let path = dir.join("mos4.osdi");
        let offset = path.metadata().unwrap().len();
        File::options()
            .append(true)
            .open(&path)
            .unwrap()
            .write_all(b"A")
            .unwrap();
        let first = OsdiLibrary::file_sha256(&path).unwrap();
        let old = load_mos4(&dir);
        let cache_dir = dir.join("cache");
        let cache = QualificationCache::with_disk_cache(&cache_dir);
        let qualify = |lib: &Arc<OsdiLibrary>| {
            lib.instance("mos4")
                .unwrap()
                .setup_cached(300., &[0, 1, GROUND, GROUND], 2, 300.15, 1e-12, &cache)
                .unwrap()
                .last_issued_epoch
        };
        assert_eq!(old.sha256(), Some(first.as_str()));
        let full = qualify(&old);
        assert!(full > 1);
        assert_eq!(qualify(&old), 1);

        // Windows locks the loaded DLL against writers.
        #[cfg(unix)]
        {
            overwrite_preserving_stamp(&path, offset, b"B");
            assert!(OsdiLibrary::file_sha256(&path).is_err());
            assert!(matches!(
                // SAFETY: Only a trailer byte outside the trusted fixture image changed.
                unsafe { OsdiLibrary::load(&path) },
                Err(OsdiError::LoadFailed(_))
            ));
            assert_eq!(old.sha256(), Some(first.as_str()));
            overwrite_preserving_stamp(&path, offset, b"A");
            assert!(Arc::ptr_eq(&old, &load_mos4(&dir)));
        }
        drop(old);
        overwrite_preserving_stamp(&path, offset, b"B");
        let second = sha256::digest(&fs::read(&path).unwrap()[..]).unwrap();
        assert_ne!(first, second);
        assert_eq!(OsdiLibrary::file_sha256(&path).unwrap(), second);
        let new = load_mos4(&dir);
        assert_eq!(new.sha256(), Some(second.as_str()));
        assert_eq!(qualify(&new), full);
        assert_eq!(qualify(&new), 1);
        assert_eq!(fs::read_dir(cache_dir).unwrap().count(), 2);
    }

    #[test]
    fn schema_three_rejects_same_length_restored_mtime_report_overwrite() {
        let dir = fixture();
        let lib = load_mos4(&dir);
        let cache = dir.join("cache");
        let evals = || build(&lib, &cache, 1e-6, false).last_issued_epoch;
        let full = evals();
        assert!(full > 1);
        assert_eq!(evals(), 1);
        let path = fs::read_dir(&cache)
            .unwrap()
            .next()
            .unwrap()
            .unwrap()
            .path();
        let valid = fs::read(&path).unwrap();
        assert_eq!(CERTIFICATION_SCHEMA, b"ZAMS-OSDI-QUAL\x0e");
        assert!(valid.starts_with(CERTIFICATION_SCHEMA));
        let end = valid.len() - 64;
        assert_eq!(
            sha256::digest(&valid[..end]).unwrap().as_bytes(),
            &valid[end..]
        );
        // A flipped time-independence bit is still a legal Boolean. Only
        // the checksum distinguishes it from the qualified report.
        let flag = end - 8 - 8;
        overwrite_preserving_stamp(&path, flag as u64, &[valid[flag] ^ 1]);
        assert_eq!(evals(), full);
        assert_eq!(fs::read(path).unwrap(), valid);
        assert_eq!(evals(), 1);
    }

    #[test]
    fn invalid_records_are_requalified_and_atomically_replaced() {
        let dir = fixture();
        let lib = load_mos4(&dir);
        let cache = dir.join("cache");
        let evals = || build(&lib, &cache, 1e-6, false).last_issued_epoch;
        let full = evals();
        assert!(full > 1);
        let path = fs::read_dir(&cache)
            .unwrap()
            .next()
            .unwrap()
            .unwrap()
            .path();
        let valid = fs::read(&path).unwrap();
        let abi = CERTIFICATION_SCHEMA.len() + 64;
        assert_eq!(
            &valid[CERTIFICATION_SCHEMA.len()..abi],
            lib.sha256().unwrap().as_bytes()
        );
        let mut corrupt = valid.clone();
        let payload = corrupt.len() - 65;
        corrupt[payload] ^= 1;
        // Recompute checksums so these exercise header and report validation.
        let end = valid.len() - 64;
        let replace = |offset: usize, value: &[u8]| {
            let mut bytes = valid.clone();
            bytes[offset..offset + value.len()].copy_from_slice(value);
            let checksum = sha256::digest(&bytes[..end]).unwrap();
            bytes[end..].copy_from_slice(checksum.as_bytes());
            bytes
        };
        let schema = CERTIFICATION_SCHEMA.len() - 1;
        let flags = end - 8 - 8;
        for bad in [
            corrupt,
            replace(schema, &[2]),
            replace(0, b"ZAMS-OSDI-QUAL\x03"), // valid checksum, stale probes
            replace(0, b"ZAMS-OSDI-QUAL\x04"), // only gmin and tnom
            replace(0, b"ZAMS-OSDI-QUAL\x05"), // fixed absolute tolerances
            replace(schema, &[8]),             // fixed artificial biases
            replace(schema, &[9]),             // high-voltage retries
            replace(schema, &[10]),            // consecutive clamped visits at A
            replace(schema, &[11]),            // single coarse secant for non-voltage potentials
            replace(schema, &[12]),            // no separate time-history verdict
            replace(schema, &[13]),            // only clamped Berkeley visits replayed
            replace(abi - 1, &[valid[abi - 1] ^ 1]),
            replace(abi, &[5]),
            replace(abi + 1, &0_u64.to_le_bytes()),
            replace(flags, &[2]),
            replace(flags + 4, &[0]), // snapshot replay failed
            replace(flags + 6, &[0]), // charge conservation failed
            replace(end - 8, &f64::NAN.to_le_bytes()),
            replace(end - 8, &f64::INFINITY.to_le_bytes()),
            replace(end - 8, &(-1.0_f64).to_le_bytes()),
            valid[..10].to_vec(),
            [valid.as_slice(), b"!"].concat(),
        ] {
            fs::write(&path, bad).unwrap();
            assert_eq!(evals(), full);
            assert_eq!(fs::read(&path).unwrap(), valid);
            assert_eq!(evals(), 1);
        }
        assert_eq!(fs::read_dir(&cache).unwrap().count(), 1);
        let original = cache.metadata().unwrap().permissions();
        let mut readonly = original.clone();
        readonly.set_readonly(true);
        fs::set_permissions(&cache, readonly).unwrap();
        let fallback = evals();
        fs::set_permissions(cache, original).unwrap();
        assert_eq!(fallback, full);
    }
}
