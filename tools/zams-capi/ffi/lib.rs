//! The only foreign boundary. Callers must follow the ownership, buffer
//! validity and synchronization rules in include/zams.h.
use crate::session::{AnalysisKind, Error, Session, MAX_SOURCE_BYTES};
use std::collections::BTreeMap;
use std::ffi::{c_char, CStr, CString};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::ptr;
use std::sync::{
    atomic::{AtomicUsize, Ordering},
    Arc, Mutex,
};

const OK: i32 = 0;
const INVALID_ARG: i32 = 1;
const UNSUPPORTED: i32 = 2;
const PARSE: i32 = 3;
const SOLVE: i32 = 4;
const PANIC: i32 = 5;
const NOT_FOUND: i32 = 6;

fn status(e: &Error) -> i32 {
    match e {
        Error::Invalid(_) => INVALID_ARG,
        Error::Unsupported(_) => UNSUPPORTED,
        Error::Parse(_) => PARSE,
        Error::Solve(_) => SOLVE,
        Error::Missing(_) => NOT_FOUND,
    }
}

pub struct ZamsSession {
    engine: Session,
    // None while a call is in progress, or if it unwound.
    error: Option<CString>,
}

pub struct ZamsResult {
    vectors: Vec<(CString, Vec<f64>)>,
    report: Option<CString>,
}

// Keep the opaque ABI 1 pointer types, but never dereference a caller's
// handle. One non-recycling ID space prevents stale and wrong-kind handles
// from aliasing a new object. Only the live objects occupy storage.
struct Handles<T>(Mutex<BTreeMap<usize, Arc<T>>>);

impl<T> Handles<T> {
    const fn new() -> Self {
        Self(Mutex::new(BTreeMap::new()))
    }

    fn insert(&self, value: T) -> crate::Result<usize> {
        static NEXT: AtomicUsize = AtomicUsize::new(0x10000);
        let id = NEXT
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |id| id.checked_add(8))
            .map_err(|_| Error::Solve("native handles exhausted".into()))?;
        self.0.lock().unwrap().insert(id, Arc::new(value));
        Ok(id)
    }

    fn get(&self, id: usize) -> Option<Arc<T>> {
        self.0.lock().unwrap().get(&id).cloned()
    }

    fn release(&self, id: usize) -> i32 {
        // Drop the object outside the registry lock. Calls already in
        // progress own an Arc and can safely complete after this point.
        let removed = self.0.lock().unwrap().remove(&id);
        if removed.is_some() {
            OK
        } else {
            INVALID_ARG
        }
    }
}

static SESSIONS: Handles<Mutex<ZamsSession>> = Handles::new();
static RESULTS: Handles<ZamsResult> = Handles::new();

fn guard<T>(fallback: T, f: impl FnOnce() -> T) -> T {
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(value) => value,
        Err(payload) => {
            // An arbitrary panic payload can itself panic during destruction.
            if let Err(nested) = catch_unwind(AssertUnwindSafe(|| drop(payload))) {
                std::mem::forget(nested);
            }
            fallback
        }
    }
}

fn valid<T>(p: *const T) -> bool {
    !p.is_null() && p.is_aligned()
}

// SAFETY: a non-null name must be readable through the terminating byte.
pub(super) unsafe fn string<'a>(p: *const c_char) -> Result<&'a str, Error> {
    if !p.is_null() {
        // SAFETY: borrowed only for this call under the C string contract.
        if let Ok(s) = unsafe { CStr::from_ptr(p) }.to_str() {
            if !s.is_empty() {
                return Ok(s);
            }
        }
    }
    Err(Error::Invalid("expected a nonempty UTF-8 string".into()))
}

fn call(p: *const ZamsSession, f: impl FnOnce(&mut Session) -> Result<(), Error>) -> i32 {
    let Some(handle) = SESSIONS.get(p.addr()) else {
        return INVALID_ARG;
    };
    let mut session = handle.lock().unwrap_or_else(|e| e.into_inner());
    session.error = None;
    match f(&mut session.engine) {
        Ok(()) => {
            session.error = Some(CString::default());
            OK
        }
        Err(error) => {
            session.error = Some(CString::new(error.to_string().replace('\0', "\\0")).unwrap());
            status(&error)
        }
    }
}

impl ZamsSession {
    fn register(engine: Session) -> crate::Result<*mut Self> {
        let session = Mutex::new(Self {
            engine,
            error: Some(CString::default()),
        });
        SESSIONS.insert(session).map(ptr::without_provenance_mut)
    }
}

impl ZamsResult {
    pub(super) fn register(self) -> crate::Result<*mut Self> {
        RESULTS.insert(self).map(ptr::without_provenance_mut)
    }

    fn new(session: &Session, kind: AnalysisKind, verify_cold: bool) -> Result<Self, Error> {
        Self::from_columns(session.eval(kind, verify_cold)?, None)
    }

    pub(super) fn from_columns(
        columns: Vec<(String, Vec<f64>)>,
        report: Option<String>,
    ) -> Result<Self, Error> {
        let vectors = columns
            .into_iter()
            .map(|(name, values)| {
                let name =
                    CString::new(name).map_err(|_| Error::Solve("NUL in vector name".into()))?;
                Ok((name, values))
            })
            .collect::<Result<_, Error>>()?;
        let report = report
            .map(CString::new)
            .transpose()
            .map_err(|_| Error::Solve("NUL in report".into()))?;
        Ok(Self { vectors, report })
    }
}

#[no_mangle]
pub extern "C" fn zams_abi_version() -> u32 {
    guard(0, || 2)
}

/// # Safety
/// A non-null out must point to a writable handle slot.
#[no_mangle]
pub unsafe extern "C" fn zams_session_open(threads: u32, out: *mut *mut ZamsSession) -> i32 {
    guard(PANIC, || {
        if !valid(out) {
            return INVALID_ARG;
        }
        // SAFETY: write, without reading the caller's uninitialized slot.
        unsafe { out.write(ptr::null_mut()) };
        let session = match Session::new(threads as usize).and_then(ZamsSession::register) {
            Ok(session) => session,
            Err(error) => return status(&error),
        };
        // SAFETY: the checked slot belongs to the caller.
        unsafe { out.write(session) };
        OK
    })
}

/// # Safety
/// Supply a serialized session and a disjoint writable output slot, or nulls.
#[no_mangle]
pub unsafe extern "C" fn zams_session_clone(
    src: *const ZamsSession,
    threads: usize,
    out: *mut *mut ZamsSession,
) -> i32 {
    // SAFETY: session_output initializes and transfers the checked handle slot.
    unsafe {
        session_output(src, out, |s| {
            ZamsSession::register(s.clone_with_workers(threads)?)
        })
    }
}

/// # Safety
/// Non-null p must be a live session with no other users.
#[no_mangle]
pub unsafe extern "C" fn zams_session_close(p: *mut ZamsSession) -> i32 {
    guard(PANIC, || SESSIONS.release(p.addr()))
}

/// # Safety
/// Non-null p must be a live session. The next mutation ends the borrow.
#[no_mangle]
pub unsafe extern "C" fn zams_last_error(p: *const ZamsSession) -> *const c_char {
    guard(ptr::null(), || {
        let Some(handle) = SESSIONS.get(p.addr()) else {
            return ptr::null();
        };
        let session = handle.lock().unwrap_or_else(|e| e.into_inner());
        session
            .error
            .as_ref()
            .map_or(c"internal panic".as_ptr(), |s| s.as_ptr())
    })
}

/// # Safety
/// Supply an exclusive session and a readable buffer of len bytes, or nulls.
#[no_mangle]
pub unsafe extern "C" fn zams_session_source_text(
    p: *mut ZamsSession,
    text: *const c_char,
    len: usize,
) -> i32 {
    guard(PANIC, || {
        let source = |s: &mut Session| {
            if text.is_null() || len == 0 || len as u64 > MAX_SOURCE_BYTES {
                return Err(Error::Invalid(
                    "expected a nonempty, bounded text buffer".into(),
                ));
            }
            // SAFETY: checked byte count, readable for the duration of this call.
            let bytes = unsafe { std::slice::from_raw_parts(text.cast::<u8>(), len) };
            let text = std::str::from_utf8(bytes).map_err(|e| Error::Invalid(e.to_string()))?;
            s.source(text, None)
        };
        call(p, source)
    })
}

/// # Safety
/// Supply an exclusive session and a terminated path, or nulls.
#[no_mangle]
pub unsafe extern "C" fn zams_session_source_file(p: *mut ZamsSession, path: *const c_char) -> i32 {
    // SAFETY: path is borrowed only during the call.
    guard(PANIC, || unsafe {
        call(p, |s| s.source_file(string(path)?))
    })
}

/// # Safety
/// Supply an exclusive session and a terminated name, or nulls.
#[no_mangle]
pub unsafe extern "C" fn zams_session_set_param(
    p: *mut ZamsSession,
    name: *const c_char,
    value: f64,
) -> i32 {
    // SAFETY: name is borrowed only during the call.
    guard(PANIC, || unsafe {
        call(p, |s| s.set_param(string(name)?, value))
    })
}

/// # Safety
/// Supply an exclusive session and a terminated name, or nulls.
#[no_mangle]
pub unsafe extern "C" fn zams_session_patch_param(
    p: *mut ZamsSession,
    name: *const c_char,
    value: f64,
) -> i32 {
    // SAFETY: name is borrowed only during the call.
    guard(PANIC, || unsafe {
        call(p, |s| s.patch_param(string(name)?, value))
    })
}

/// # Safety
/// A non-null session must be live and exclusively borrowed.
#[no_mangle]
pub unsafe extern "C" fn zams_session_set_temp(p: *mut ZamsSession, temp_c: f64) -> i32 {
    guard(PANIC, || call(p, |s| s.set_temp(temp_c)))
}

// SAFETY: supply a disjoint writable handle slot or null. Both opaque
// pointer handles and snapshot IDs have an invalid zero default.
pub(super) unsafe fn session_output<T: Default>(
    p: *const ZamsSession,
    out: *mut T,
    run: impl FnOnce(&Session) -> crate::Result<T>,
) -> i32 {
    guard(PANIC, || {
        if valid(out) {
            unsafe { out.write(T::default()) };
        }
        call(p, |s| {
            if !valid(out) {
                return Err(crate::invalid("missing output handle"));
            }
            let handle = run(s)?;
            // Transfer ownership only after all fallible work.
            unsafe { out.write(handle) };
            Ok(())
        })
    })
}

macro_rules! run {
    ($name:ident, $kind:ident) => {
        run!($name, |s| ZamsResult::new(s, AnalysisKind::$kind, false));
    };
    ($name:ident, |$s:ident $(, $arg:ident: $ty:ty)*| $result:expr) => {
        /// # Safety
        /// Supply a serialized session, readable inputs as specified in zams.h
        /// and a disjoint writable output slot, or nulls.
        #[no_mangle]
        pub unsafe extern "C" fn $name(
            p: *mut $crate::ffi::ZamsSession,
            $($arg: $ty,)*
            out: *mut *mut $crate::ffi::ZamsResult,
        ) -> i32 {
            // SAFETY: session_output checks the handle and output slot. All
            // input borrows end before the owned result is registered.
            unsafe {
                $crate::ffi::session_output(p, out, |$s| ($result)?.register())
            }
        }
    };
}
pub(super) use run;

run!(zams_session_run_op, Op);
run!(zams_session_run_dc, Dc);
run!(zams_session_run_tran, Tran);
run!(zams_session_run_ac, Ac);
run!(zams_session_run_sp, Sp);
run!(zams_session_run_noise, Noise);

/// # Safety
/// Non-null result must be live throughout this call.
#[no_mangle]
pub unsafe extern "C" fn zams_result_vector_count(result: *const ZamsResult) -> usize {
    guard(0, || {
        RESULTS.get(result.addr()).map_or(0, |r| r.vectors.len())
    })
}

/// # Safety
/// Non-null result must be live until the returned name is no longer used.
#[no_mangle]
pub unsafe extern "C" fn zams_result_vector_name(
    result: *const ZamsResult,
    idx: usize,
) -> *const c_char {
    guard(ptr::null(), || {
        let Some(result) = RESULTS.get(result.addr()) else {
            return ptr::null();
        };
        result
            .vectors
            .get(idx)
            .map_or(ptr::null(), |v| v.0.as_ptr())
    })
}

/// # Safety
/// Supply a live result, a terminated name and disjoint writable outputs, or
/// nulls. The data borrow must end before zams_result_free.
#[no_mangle]
pub unsafe extern "C" fn zams_result_vector_view(
    result: *const ZamsResult,
    name: *const c_char,
    data: *mut *const f64,
    len: *mut usize,
) -> i32 {
    guard(PANIC, || {
        if valid(data) {
            // SAFETY: initialize each supplied slot independently.
            unsafe { data.write(ptr::null()) };
        }
        if valid(len) {
            // SAFETY: as above.
            unsafe { len.write(0) };
        }
        let Some(result) = RESULTS.get(result.addr()) else {
            return INVALID_ARG;
        };
        if !valid(data) || !valid(len) {
            return INVALID_ARG;
        }
        // SAFETY: both inputs are readable and live throughout the lookup.
        let Ok(name) = (unsafe { string(name) }) else {
            return INVALID_ARG;
        };
        let Some((_, values)) = result
            .vectors
            .iter()
            .find(|(n, _)| n.as_bytes() == name.as_bytes())
        else {
            return NOT_FOUND;
        };
        // SAFETY: distinct initialized slots, pointing into immutable result storage.
        unsafe {
            data.write(values.as_ptr());
            len.write(values.len());
        }
        OK
    })
}

/// # Safety
/// Non-null result must be a live result with no remaining borrows.
#[no_mangle]
pub unsafe extern "C" fn zams_result_free(result: *mut ZamsResult) -> i32 {
    guard(PANIC, || RESULTS.release(result.addr()))
}

#[test]
fn unwind_sets_only_the_failing_session_error() {
    // SAFETY: both handles are live and uniquely owned for the test.
    unsafe {
        let mut p = ptr::null_mut();
        let mut other = ptr::null_mut();
        assert_eq!(zams_session_open(1, &mut p), OK);
        assert_eq!(zams_session_open(4, &mut other), OK);
        assert_eq!(zams_session_set_temp(other, 25.), INVALID_ARG);
        let previous = CStr::from_ptr(zams_last_error(other)).to_owned();
        assert_eq!(previous.as_c_str(), c"source a deck first");
        let rc = guard(PANIC, || call(p, |_| panic!("injected panic")));
        assert_eq!(rc, PANIC);
        assert_eq!(CStr::from_ptr(zams_last_error(p)), c"internal panic");
        assert_eq!(CStr::from_ptr(zams_last_error(other)), previous.as_c_str());
        let text = b"title\nV1 x 0 1\nR1 x 0 1k\n.end";
        assert_eq!(
            zams_session_source_text(p, text.as_ptr().cast(), text.len()),
            OK
        );
        assert!(CStr::from_ptr(zams_last_error(p)).is_empty());
        assert_eq!(zams_session_close(p), OK);
        assert_eq!(CStr::from_ptr(zams_last_error(other)), previous.as_c_str());
        assert_eq!(zams_session_close(other), OK);
    }
}

pub(crate) fn builtin_builder(
    deck: &zams_solve::SpiceDeck,
) -> crate::Result<zams_solve::CircuitBuilder> {
    if !deck.libraries.is_empty() {
        return Err(Error::Unsupported("external models require the CLI".into()));
    }
    // SAFETY: with no libraries the builder cannot load native callbacks.
    unsafe { deck.circuit_builder() }.map_err(|e| Error::Parse(e.to_string()))
}

#[path = "analysis.rs"]
mod analysis;
pub(super) use analysis::array;
