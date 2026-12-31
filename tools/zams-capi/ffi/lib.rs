//! Exercise session isolation and bounded diagnostics without foreign handles.
use super::{session::Session, Result};
use std::panic::{catch_unwind, AssertUnwindSafe};

#[path = "analysis.rs"]
mod analysis;

fn report_call<T>(out: &mut Option<T>, error: &mut [u8], run: impl FnOnce() -> Result<T>) {
    *out = None;
    let message = match catch_unwind(AssertUnwindSafe(run)) {
        Ok(Ok(value)) => {
            *out = Some(value);
            String::new()
        }
        Ok(Err(e)) => e.to_string(),
        Err(_) => "internal panic".to_owned(),
    };
    let n = message.floor_char_boundary(error.len() - 1);
    error[..n].copy_from_slice(&message.as_bytes()[..n]);
    error[n] = 0;
}

#[test]
fn unwind_sets_only_the_failing_session_error() {
    let mut first = Session::new(1).unwrap();
    let mut other = Session::new(4).unwrap();
    let mut out = None;
    let mut error = [0; 64];
    let mut previous = [0; 64];
    report_call(&mut out, &mut previous, || other.set_temp(25.));
    assert_eq!(&previous[..20], b"source a deck first\0");
    let saved = previous;
    report_call(&mut out, &mut error, || panic!("injected panic"));
    assert_eq!(&error[..15], b"internal panic\0");
    assert_eq!(previous, saved);
    report_call(&mut out, &mut error, || {
        first.source("title\nV1 x 0 1\nR1 x 0 1k\n.end", None)
    });
    assert!(out.is_some());
    assert_eq!(error[0], 0);
    assert_eq!(previous, saved);
    assert!(other.set_temp(25.).is_err());
}
