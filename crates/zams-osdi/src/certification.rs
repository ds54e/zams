//! Sweep-local certificates contain only the numerical classification. Native storage,
//! snapshot owners and caller-declared common-mode symmetries belong to each arena.
use super::*;
use std::cell::RefCell;
use std::collections::{BTreeMap, VecDeque};
use std::hash::{DefaultHasher, Hash, Hasher};
use std::sync::Mutex;

#[derive(PartialEq, Eq, Hash)]
enum NonReal {
    Int(i32),
    String(Option<CString>),
}

#[derive(Default, PartialEq, Eq, Hash)]
struct Class {
    library_hash: u64,
    descriptor: usize,
    model_param_hash: u64,
    non_real_instance_params: Vec<(u32, Option<Value>, NonReal)>,
    real_instance_settings: Vec<(u32, u64)>,
    num_connected_terminals: usize,
    node_mapping: Vec<u32>,
    collapse_bits: Vec<u8>,
    num_states: usize,
    temperature: u64,
    tnom: u64,
    gmin: u64,
}

const MAX_CERTIFICATES: usize = 1024;

/// Successful full qualifications shared by deck builders and their worker forks.
/// At capacity, admitting a new class evicts the oldest certificate.
#[derive(Default)]
pub struct QualificationCache {
    entries: Mutex<Certificates>,
}

#[derive(Default)]
struct Certificates {
    reports: HashMap<Arc<Class>, PurityReport>,
    order: VecDeque<Arc<Class>>,
}

// Worker threads build many independent arenas serially. Reuse only scratch
// capacity across witnesses. Each capture replaces all values and pointer holes.
#[derive(Default)]
struct WitnessScratch {
    entry: StateImage,
    evaluated: StateImage,
    bias: Vec<f64>,
    stamp: [Vec<u64>; 6],
}

// Borrow in place instead of moving the class and both state images in and
// out of TLS for every worker instance. Nested setup gets private scratch.
thread_local! {
    static LOOKUP_CLASS: RefCell<Class> = Default::default();
    static WITNESS: RefCell<WitnessScratch> = Default::default();
}

impl QualificationCache {
    pub(super) fn certify(&self, arena: &mut OsdiArena) -> Result<PurityReport> {
        // Keep the lookup buffers on a hit. Only a newly published certificate
        // takes ownership of them, and each arena still supplies its own values.
        LOOKUP_CLASS.with(|slot| match slot.try_borrow_mut() {
            Ok(mut class) => self.certify_arena(arena, &mut class),
            Err(_) => self.certify_arena(arena, &mut Class::default()),
        })
    }

    fn certify_arena(&self, arena: &mut OsdiArena, class: &mut Class) -> Result<PurityReport> {
        let cacheable = arena.qualification_class(class)?;
        // Apply the same transient stamp and replay checks on first use and reuse.
        let max = arena.qualification_witness()?;
        if cacheable {
            let hit = self.entries.lock().unwrap().reports.get(&*class).cloned();
            if let Some(mut report) = hit {
                report.max_col_sum = report.max_col_sum.max(max);
                return Ok(report);
            }
        }

        // Run native callbacks outside the lock. Concurrent first users may both
        // qualify, but a failed or partially probed report is never published.
        let mut report = arena.full_report()?;
        report.max_col_sum = report.max_col_sum.max(max);
        report.require_charge_conservation()?;
        if !report.snapshot_replays {
            return Err(invalid("OSDI instance cannot replay a snapshot"));
        }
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
        Ok(report)
    }
}

impl OsdiArena {
    pub(super) fn qualification_witness(&mut self) -> Result<f64> {
        WITNESS.with(|slot| match slot.try_borrow_mut() {
            Ok(mut scratch) => self.witness(&mut scratch),
            Err(_) => self.witness(&mut WitnessScratch::default()),
        })
    }

    fn qualification_class(&mut self, class: &mut Class) -> Result<bool> {
        // No possible nonzero bias, or a non-scalar/unknown discrete input
        // we cannot represent exactly: qualify the individual instance.
        let Some(library_hash) = self.lib.file_hash() else {
            return Ok(false);
        };
        if self.active_nodes() == 0 {
            return Ok(false);
        }
        let lib = self.lib.clone();
        let m = &lib.models[self.id];
        class.non_real_instance_params.clear();
        for &p in &m.non_real_instance_params {
            if p.len != 0 {
                return Ok(false);
            }
            let slot = self.access(p, ParamScope::Instance, false)?;
            let value = match p.flags & PARA_TY_MASK {
                PARA_TY_INT => NonReal::Int(unsafe { slot.cast::<i32>().read() }),
                PARA_TY_STR => {
                    let ptr = unsafe { slot.cast::<*const c_char>().read() };
                    NonReal::String(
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
        let model_param_hash = *self.configured_model.param_hash.get_or_init(|| {
            // Descriptor IDs resolve aliases. The last assignment wins and the
            // presence of the ID distinguishes an explicit value from a default.
            let settings: BTreeMap<_, _> = self
                .configured_model
                .settings
                .iter()
                .map(|s| (s.param.id, &s.value))
                .collect();
            let mut hash = DefaultHasher::new();
            settings.hash(&mut hash);
            hash.finish()
        });
        // In the pinned PSP103VA source DELVTO is an additive offset to
        // VFB_T (PSP103_scaling / PSP103_macrodefs). It selects neither
        // topology nor callback implementations. Share its threshold-offset
        // class only for small mismatch draws on this specific model image.
        // Other descriptors can branch on any real input, even one named DELVTO.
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
        class.library_hash = library_hash;
        class.descriptor = self.id;
        class.model_param_hash = model_param_hash;
        class.num_connected_terminals = self.scatter.terminals.len();
        class.node_mapping.clone_from(&self.scatter.node_mapping);
        class.collapse_bits.clone_from(&self.scatter.collapse_bits);
        class.num_states = self.num_states();
        class.temperature = self.temperature.to_bits();
        class.tnom = self.tnom.to_bits();
        class.gmin = self.gmin.to_bits();
        Ok(true)
    }

    fn witness(&mut self, scratch: &mut WitnessScratch) -> Result<f64> {
        let WitnessScratch {
            bias,
            entry,
            evaluated,
            stamp,
        } = scratch;
        bias.clear();
        bias.resize(self.active_nodes(), 0.);
        // Keep auxiliary noise/flow unknowns at rest when ports are available.
        if self.scatter.terminal_columns.is_empty() {
            for (i, v) in bias.iter_mut().enumerate() {
                *v = 0.75 / (1 + i) as f64;
            }
        } else {
            for &col in &self.scatter.terminal_columns {
                bias[col as usize] = 0.75 / (1. + f64::from(col));
            }
        }
        self.capture(entry);
        let result = (|| {
            let out = self.eval_newton_with_gmin(bias, 1e-9, ANALYSIS_TRAN, self.gmin)?;
            let (ok, max_col_sum) = crate::purity::conservation(out.scatter, out.jq, 1e-9);
            if !ok {
                return Err(OsdiError::ChargeNotConserved { max_col_sum });
            }
            self.check_total_charge()?;
            for (saved, values) in stamp.iter_mut().zip(self.witness_values()) {
                if values.iter().any(|v| !v.is_finite()) {
                    return Err(invalid("nonfinite transient qualification witness"));
                }
                saved.clear();
                saved.extend(values.iter().map(|v| v.to_bits()));
            }

            // Replay the evaluated snapshot through the native loaders. This
            // exercises pointer rebinding and the actual stamp with one eval.
            self.capture(evaluated);
            self.restore_image(entry);
            self.restore_image(evaluated);
            self.load_stamp(ANALYSIS_TRAN, EvalMode::Newton);
            if !self
                .witness_values()
                .into_iter()
                .zip(stamp.iter())
                .all(|(values, saved)| values.iter().map(|v| v.to_bits()).eq(saved.iter().copied()))
            {
                return Err(invalid("transient qualification snapshot replay mismatch"));
            }
            Ok(max_col_sum)
        })();
        self.restore_image(entry);
        result
    }

    fn witness_values(&self) -> [&[f64]; 6] {
        let l = &self.layout;
        // Include the loader's discarded ground row and next-state values.
        [
            l.residual[0],
            l.residual[1],
            l.jac[0],
            l.jac[1],
            l.state,
            l.prev_solve,
        ]
        .map(|buf| self.storage.values(buf))
    }
}
