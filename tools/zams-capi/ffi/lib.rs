//! The only foreign boundary. Callers must follow the ownership, buffer
//! validity and synchronization rules in include/zams.h.
#![deny(unsafe_op_in_unsafe_fn)]

#[path = "../src/session.rs"]
mod session;

use session::Session;
use std::ffi::{c_char, CStr, CString};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::ptr;
use zams_cli::embedded::{AnalysisKind, Error};
use zams_cli::source_text::MAX_SOURCE_BYTES;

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
}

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
unsafe fn string<'a>(p: *const c_char) -> Result<&'a str, Error> {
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

// SAFETY: the session, if supplied, is live and exclusively borrowed.
unsafe fn call(p: *mut ZamsSession, f: impl FnOnce(&mut Session) -> Result<(), Error>) -> i32 {
    if !valid(p) {
        return INVALID_ARG;
    }
    // SAFETY: checked above, exclusive for the duration of this call.
    let session = unsafe { &mut *p };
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

impl ZamsResult {
    fn new(session: &Session, kind: AnalysisKind) -> Result<Self, Error> {
        let vectors = session
            .run(kind)?
            .into_iter()
            .map(|(name, values)| {
                let name =
                    CString::new(name).map_err(|_| Error::Solve("NUL in vector name".into()))?;
                Ok((name, values))
            })
            .collect::<Result<_, Error>>()?;
        Ok(Self { vectors })
    }
}

#[no_mangle]
pub extern "C" fn zams_abi_version() -> u32 {
    guard(0, || 1)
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
        let Ok(engine) = Session::new(threads) else {
            return INVALID_ARG;
        };
        let session = Box::new(ZamsSession {
            engine,
            error: Some(CString::default()),
        });
        // SAFETY: transfer ownership of this box to the caller.
        unsafe { out.write(Box::into_raw(session)) };
        OK
    })
}

/// # Safety
/// Non-null p must be a live session with no other users.
#[no_mangle]
pub unsafe extern "C" fn zams_session_close(p: *mut ZamsSession) -> i32 {
    guard(PANIC, || {
        if !valid(p) {
            return INVALID_ARG;
        }
        // SAFETY: the matching open transferred exactly one box.
        drop(unsafe { Box::from_raw(p) });
        OK
    })
}

/// # Safety
/// Non-null p must be a live session. The next mutation ends the borrow.
#[no_mangle]
pub unsafe extern "C" fn zams_last_error(p: *const ZamsSession) -> *const c_char {
    guard(ptr::null(), || {
        if !valid(p) {
            return ptr::null();
        }
        // SAFETY: C serializes access, including this borrowed error.
        unsafe { &*p }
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
        // SAFETY: input and session are disjoint.
        unsafe { call(p, source) }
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
/// A non-null session must be live and exclusively borrowed.
#[no_mangle]
pub unsafe extern "C" fn zams_session_set_temp(p: *mut ZamsSession, temp_c: f64) -> i32 {
    // SAFETY: the caller serializes access.
    guard(PANIC, || unsafe { call(p, |s| s.set_temp(temp_c)) })
}

macro_rules! run {
    ($name:ident, $kind:ident) => {
        /// # Safety
        /// Supply an exclusive session and a disjoint writable output slot, or nulls.
        #[no_mangle]
        pub unsafe extern "C" fn $name(p: *mut ZamsSession, out: *mut *mut ZamsResult) -> i32 {
            guard(PANIC, || {
                if valid(out) {
                    // SAFETY: initialize the output even on a null session.
                    unsafe { out.write(ptr::null_mut()) };
                }
                let run = |s: &mut Session| {
                    if !valid(out) {
                        return Err(Error::Invalid("missing result output".into()));
                    }
                    let result = Box::new(ZamsResult::new(s, AnalysisKind::$kind)?);
                    // SAFETY: transfer ownership only after all fallible work.
                    unsafe { out.write(Box::into_raw(result)) };
                    Ok(())
                };
                // SAFETY: the session is exclusive and disjoint from out.
                unsafe { call(p, run) }
            })
        }
    };
}

run!(zams_session_run_op, Op);
run!(zams_session_run_dc, Dc);
run!(zams_session_run_tran, Tran);
run!(zams_session_run_ac, Ac);

/// # Safety
/// Non-null result must be live throughout this call.
#[no_mangle]
pub unsafe extern "C" fn zams_result_vector_count(result: *const ZamsResult) -> usize {
    guard(0, || {
        if !valid(result) {
            return 0;
        }
        // SAFETY: immutable borrow of a live result.
        unsafe { &*result }.vectors.len()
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
        if !valid(result) {
            return ptr::null();
        }
        // SAFETY: names live in the immutable result.
        unsafe { &*result }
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
        if !valid(result) || !valid(data) || !valid(len) {
            return INVALID_ARG;
        }
        // SAFETY: both inputs are readable and live throughout the lookup.
        let Ok(name) = (unsafe { string(name) }) else {
            return INVALID_ARG;
        };
        let result = unsafe { &*result };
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
    guard(PANIC, || {
        if !valid(result) {
            return INVALID_ARG;
        }
        // SAFETY: take back the unique box transferred by run.
        drop(unsafe { Box::from_raw(result) });
        OK
    })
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
