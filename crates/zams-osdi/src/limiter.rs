use crate::abi::*;
use crate::library::{invalid, name};
use crate::{OsdiError, Result};
use libloading::Library;
use std::collections::BTreeMap;
use std::ffi::{CStr, c_char};
use std::io::Write;
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, Ordering};

// Some compilers log $fatal and return without setting EVAL_RET_FLAG_FATAL.
// The handle identifies one synchronous call. Never dereference a pointer
// returned by the library, or serialize ordinary evaluations on the log lock.
static FATALS: Mutex<BTreeMap<usize, String>> = Mutex::new(BTreeMap::new());
static PENDING: AtomicBool = AtomicBool::new(false);

pub(crate) fn check_log(handle: Data) -> Result<()> {
    if PENDING.load(Ordering::Acquire) {
        let mut messages = FATALS.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(message) = messages.remove(&handle.addr()) {
            PENDING.store(!messages.is_empty(), Ordering::Release);
            return Err(OsdiError::FatalMessage(message));
        }
    }
    Ok(())
}

// OSDI returns the simulator's opaque eval handle to the logger. Tag only
// synthetic biases, even when another arena is solving with the same DSO.
pub(crate) fn probe_handle() -> Data {
    static PROBE: u8 = 0;
    std::ptr::from_ref(&PROBE).cast_mut().cast()
}

unsafe extern "C" fn log(_handle: Data, msg: *mut c_char, level: u32) {
    if msg.is_null() || _handle == probe_handle() {
        return;
    }
    // The native caller owns the message, including on formatting errors.
    // SAFETY: The caller supplies a live NUL-terminated message and null was rejected above.
    let msg = unsafe { CStr::from_ptr(msg) }.to_string_lossy();
    let (label, stderr) = match level & LOG_LVL_MASK {
        LOG_LVL_DEBUG => ("OSDI(debug)", false),
        LOG_LVL_DISPLAY => ("OSDI", false),
        LOG_LVL_INFO => ("OSDI(info)", false),
        LOG_LVL_WARN => ("OSDI(warn)", true),
        LOG_LVL_ERR => ("OSDI(err)", true),
        LOG_LVL_FATAL => ("OSDI(fatal)", true),
        _ => ("OSDI(unknown)", true),
    };
    let (prefix, suffix) = if level & LOG_FMT_ERR != 0 {
        ("failed to format\"", "\"\n")
    } else {
        ("", "")
    };
    if level & LOG_LVL_MASK == LOG_LVL_FATAL && !_handle.is_null() {
        let mut messages = FATALS.lock().unwrap_or_else(|e| e.into_inner());
        messages
            .entry(_handle.addr())
            .or_insert_with(|| format!("{prefix}{msg}{suffix}").trim_end().to_owned());
        PENDING.store(true, Ordering::Release);
        return;
    }
    // Direct stdout writes bypass Rust's per-test capture and can interrupt
    // another test's result. Keep I/O failures inside the native callback.
    if stderr {
        let _ = write!(std::io::stderr().lock(), "{label}: {prefix}{msg}{suffix}");
    } else if cfg!(panic = "abort") {
        let _ = write!(std::io::stdout().lock(), "{label}: {prefix}{msg}{suffix}");
    } else {
        let _ = std::panic::catch_unwind(|| print!("{label}: {prefix}{msg}{suffix}"));
    }
}

// OpenVAF passes the current Newton iterate first, then the prior iterate.
unsafe extern "C" fn pnjlim(
    init: bool,
    check: *mut bool,
    v: f64,
    old: f64,
    vt: f64,
    crit: f64,
) -> f64 {
    let fallback = if old.is_finite() { old } else { 0.0 };
    let (result, limited) = if init {
        (if crit.is_finite() { crit } else { fallback }, true)
    } else if !v.is_finite()
        || !old.is_finite()
        || !vt.is_finite()
        || vt <= 0.0
        || !crit.is_finite()
    {
        (fallback, true)
    } else if v > crit && (v - old).abs() > vt + vt && (old > 0.0 || v > 0.0) {
        let result = if old <= 0.0 {
            // Start from zero when crossing out of reverse bias.
            vt * (v / vt).ln_1p()
        } else {
            // Compress only the excess beyond two thermal voltages. log1p
            // joins the unrestricted step with unit slope at the knee.
            // Taking log(excess) instead could reverse a small forward step.
            let delta = (v - old) / vt;
            let step = vt * (2.0 + (delta.abs() - 2.0).ln_1p());
            old + step.copysign(delta)
        };
        // Even finite inputs can overflow the ratios or the final voltage.
        if result.is_finite() {
            let result = result.clamp(old.min(v), old.max(v));
            (result, result != v)
        } else {
            (fallback, true)
        }
    } else if v < 0.0 {
        let floor = if old > 0.0 {
            -old - 1.0
        } else {
            2.0 * old - 1.0
        };
        (v.max(floor), v < floor)
    } else {
        (v, false)
    };
    if !check.is_null() && limited {
        // SAFETY: The native caller owns a writable flag for this call. A bool has byte
        // alignment and null was excluded.
        unsafe { *check = true }
    }
    result
}

unsafe extern "C" fn limvds(init: bool, check: *mut bool, v: f64, old: f64) -> f64 {
    let result = if init {
        0.1
    } else if old >= 3.5 {
        if v > old {
            v.min(3.0 * old + 2.0)
        } else if v < 3.5 {
            v.max(2.0)
        } else {
            v
        }
    } else if v > old {
        v.min(4.0)
    } else {
        v.max(-0.5)
    };
    if !check.is_null() && (init || result != v) {
        // SAFETY: The native caller owns a writable flag for this call. A bool has byte
        // alignment and null was excluded.
        unsafe { *check = true }
    }
    result
}

// ngspice osdi_limitlog / DEVlimitlog. The callback owns its check flag.
unsafe extern "C" fn limitlog(init: bool, check: *mut bool, v: f64, old: f64, tol: f64) -> f64 {
    let (result, limited) = if !v.is_finite() || !old.is_finite() || !tol.is_finite() || tol <= 0. {
        (if v.is_finite() { v } else { 0. }, true)
    } else if init {
        (0., true)
    } else if v > old + tol {
        (old + tol + ((v - old) / tol).log10(), true)
    } else if v < old - tol {
        (old - tol - ((old - v) / tol).log10(), true)
    } else {
        (v, false)
    };
    if !check.is_null() {
        // SAFETY: The native caller supplies a writable flag when non-null.
        unsafe { *check = limited }
    }
    result
}

unsafe extern "C" fn fetlim(init: bool, check: *mut bool, v: f64, old: f64, threshold: f64) -> f64 {
    let over = old - threshold;
    let high = 2.0 * over.abs() + 2.0;
    let low = over.abs() + 1.0;
    let on = threshold + 3.5;
    let delta = v - old;
    let result = if init {
        threshold + 0.1
    } else if old >= threshold && old >= on {
        if delta <= 0.0 && v < on {
            v.max(threshold + 2.0)
        } else if -delta > low {
            old - low
        } else if delta >= high {
            old + high
        } else {
            v
        }
    } else if old >= threshold {
        if delta <= 0.0 {
            v.max(threshold - 0.5)
        } else {
            v.min(threshold + 4.0)
        }
    } else if delta <= 0.0 {
        if -delta > high { old - high } else { v }
    } else if v <= threshold + 0.5 {
        if delta > low { old + low } else { v }
    } else {
        threshold + 0.5
    };
    if !check.is_null() && (init || result != v || !result.is_finite()) {
        // SAFETY: The native caller owns a writable flag for this call. A bool has byte
        // alignment and null was excluded.
        unsafe { *check = true }
    }
    result
}

/// The caller serializes registration across handles. Identical slots are only
/// read on subsequent loads, including when another arena is evaluating.
pub(crate) unsafe fn register(lib: &Library) -> Result<()> {
    // SAFETY: The loader serializes registration. The trusted DSO provides writable ABI slots
    // and the declared table extent. Check each symbol before dereferencing and install only
    // matching callback signatures.
    unsafe {
        let table = lib.get::<*mut OsdiLimFunction>(b"OSDI_LIM_TABLE");
        let len = lib.get::<*const u32>(b"OSDI_LIM_TABLE_LEN");
        match (table, len) {
            (Ok(t), Ok(n)) => {
                if n.is_null() || !n.is_aligned() || t.is_null() || !t.is_aligned() {
                    return Err(invalid("limiter table"));
                }
                let count = **n as usize;
                if count > isize::MAX as usize / size_of::<OsdiLimFunction>() {
                    return Err(invalid("limiter table length"));
                }
                for i in 0..count {
                    let entry = t.add(i);
                    let key = name((*entry).name)?;
                    let p = match (key.as_str(), (*entry).num_args) {
                        ("pnjlim", 2) => pnjlim as *const () as Data,
                        ("limvds", 0) => limvds as *const () as Data,
                        ("limitlog", 1) => limitlog as *const () as Data,
                        ("fetlim", 1) => fetlim as *const () as Data,
                        (_, n) => {
                            return Err(OsdiError::UnsupportedFeature(format!(
                                "limiter {key}/{n}"
                            )));
                        }
                    };
                    if (*entry).func_ptr != p {
                        (*entry).func_ptr = p;
                    }
                }
            }
            (Ok(_), Err(_)) => return Err(OsdiError::MissingSymbol("OSDI_LIM_TABLE_LEN")),
            (Err(_), Ok(n)) if n.is_null() || !n.is_aligned() || **n != 0 => {
                return Err(OsdiError::MissingSymbol("OSDI_LIM_TABLE"));
            }
            _ => {}
        }
        for key in [b"osdi_log".as_slice(), b"OSDI_LOG"] {
            if let Ok(slot) = lib.get::<*mut Data>(key) {
                if slot.is_null() || !slot.is_aligned() {
                    return Err(invalid("log slot"));
                }
                let p = log as *const () as Data;
                if **slot != p {
                    **slot = p
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn limitlog(init: bool, check: &mut bool, v: f64, old: f64, tol: f64) -> f64 {
        // SAFETY: Both a null flag and an exclusively borrowed local are valid.
        unsafe {
            let result = super::limitlog(init, check, v, old, tol);
            assert_eq!(
                super::limitlog(init, std::ptr::null_mut(), v, old, tol),
                result
            );
            result
        }
    }

    fn pnjlim(init: bool, check: &mut bool, v: f64, old: f64, vt: f64, crit: f64) -> f64 {
        // SAFETY: The flag is exclusively borrowed for the duration of this call.
        unsafe { super::pnjlim(init, check, v, old, vt, crit) }
    }

    #[test]
    fn limitlog_matches_ngspice_init_knees_and_both_directions() {
        let mut check = false;
        assert_eq!(limitlog(true, &mut check, 101., 50., 10.), 0.);
        assert!(check);
        for (v, expected) in [
            (150., 61.),
            (60., 60.),
            (40., 40.),
            (-950., 38.),
            (51., 51.),
        ] {
            check = v == expected;
            assert_eq!(limitlog(false, &mut check, v, 50., 10.), expected);
            assert_eq!(check, v != expected);
        }
        for _ in 0..2 {
            assert_eq!(limitlog(false, &mut check, f64::NAN, 1., 10.), 0.);
            assert!(check);
        }
    }

    #[test]
    fn limitlog_flags_invalid_inputs_and_returns_a_finite_value() {
        for (v, old, tol, expected) in [
            (0., f64::INFINITY, 10., 0.),
            (1., 0., 0., 1.),
            (5., 0., -1., 5.),
            (5., 0., f64::NAN, 5.),
            (-5., 0., f64::INFINITY, -5.),
            (5., f64::NAN, 10., 5.),
            (5., f64::NEG_INFINITY, 10., 5.),
            (f64::NAN, 50., 10., 0.),
            (f64::INFINITY, 50., 10., 0.),
            (f64::NEG_INFINITY, 50., 10., 0.),
        ] {
            for init in [false, true] {
                let mut check = false;
                assert_eq!(limitlog(init, &mut check, v, old, tol), expected);
                assert!(check, "init={init}, v={v}, old={old}, tol={tol}");
            }
        }
    }

    #[test]
    fn limitlog_is_continuous_at_both_knees() {
        for sign in [-1., 1.] {
            let mut check = true;
            for step in [1. - 1e-8, 1.] {
                let v = sign * step;
                assert_eq!(limitlog(false, &mut check, v, 0., 1.), v);
                assert!(!check);
            }
            let step = 1. + 1e-8;
            let limited = sign * limitlog(false, &mut check, sign * step, 0., 1.);
            assert!(limited > 1. && limited < step);
            assert!(check);
        }
    }

    #[test]
    fn log_borrows_sender_owned_message() {
        let msg = c"static OSDI message\n".as_ptr().cast_mut();
        for level in [LOG_LVL_DISPLAY, LOG_LVL_WARN, LOG_LVL_WARN | LOG_FMT_ERR] {
            // SAFETY: msg points to a static NUL-terminated string which log only borrows.
            unsafe { log(std::ptr::null_mut(), msg, level) }
        }
    }

    #[test]
    fn fetlim_preserves_check_on_unclamped_input() {
        let mut check = true;
        // SAFETY: The flag is an exclusively borrowed local for the duration of this call.
        assert_eq!(unsafe { fetlim(false, &mut check, 0.6, 0.5, 0.4) }, 0.6);
        assert!(check);
        check = false;
        // SAFETY: The flag is an exclusively borrowed local for the duration of this call.
        assert_eq!(unsafe { fetlim(true, &mut check, 0.5, 0.5, 0.4) }, 0.5);
        assert!(check);
    }

    #[test]
    fn limvds_matches_ngspice_in_both_regions() {
        for (v, old, expected) in [
            (16.0, 4.0, 14.0),
            (-1.0, 3.5, 2.0),
            (3.5, 4.0, 3.5),
            (10.0, 3.0, 4.0),
            (-2.0, 3.0, -0.5),
        ] {
            let mut check = false;
            // SAFETY: The flag is an exclusively borrowed local for the duration of this call.
            assert_eq!(unsafe { limvds(false, &mut check, v, old) }, expected);
            assert_eq!(check, v != expected);
        }
    }

    #[test]
    fn limvds_initializes_and_preserves_check() {
        let mut check = false;
        // SAFETY: The flag is an exclusively borrowed local for the duration of this call.
        assert_eq!(unsafe { limvds(true, &mut check, 0.1, 1.0) }, 0.1);
        assert!(check);
        // SAFETY: The flag is an exclusively borrowed local for the duration of this call.
        assert_eq!(unsafe { limvds(false, &mut check, 0.2, 0.1) }, 0.2);
        assert!(check);
    }

    #[test]
    fn pnjlim_preserves_check_on_unclamped_input() {
        let mut check = true;
        assert_eq!(pnjlim(false, &mut check, 0.2, 0.1, 0.026, 0.6), 0.2);
        assert!(check);
    }

    #[test]
    fn pnjlim_compresses_both_directions_continuously_at_two_vt() {
        // Exactly representable knee, with both endpoints above vcrit.
        let old = 1.0;
        let vt = 0.03125;
        for sign in [-1., 1.] {
            let mut prior = 0.;
            for units in [1.9, 2., 2.000001, 2.01, 2.5, 3., 6., 10.] {
                let v = old + sign * units * vt;
                let mut check = false;
                let limited = pnjlim(false, &mut check, v, old, vt, 0.6);
                let step = sign * (limited - old);
                assert!(step > prior && step <= (v - old).abs());
                assert_eq!(check, units > 2.);
                assert_eq!(limited != v, check);
                prior = step;
            }
        }
    }

    #[test]
    fn pnjlim_crosses_zero_without_reversing_and_reaches_fixed_bias() {
        for v in [0.001, 0.8, 1.8] {
            let mut old = -1.;
            let mut check = false;
            for _ in 0..20 {
                check = false;
                let next = pnjlim(false, &mut check, v, old, 0.026, 0.);
                assert!(next > 0. && next <= v);
                if !check {
                    assert_eq!(next, v);
                    break;
                }
                assert!(next > old);
                old = next;
            }
            assert!(!check, "did not settle at {v}");
        }
    }

    #[test]
    fn pnjlim_initializes_to_finite_critical_voltage_or_fallback() {
        for old in [-0.1, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for crit in [0.6, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                let mut check = false;
                let result = pnjlim(true, &mut check, f64::NAN, old, f64::NAN, crit);
                let expected = if crit.is_finite() {
                    crit
                } else if old.is_finite() {
                    old
                } else {
                    0.0
                };
                assert_eq!(result, expected);
                assert!(check);
            }
        }
    }

    #[test]
    fn pnjlim_guards_nonfinite_and_nonpositive_inputs() {
        for invalid in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for (v, old, vt, crit, expected) in [
                (invalid, -0.1, 0.026, 0.6, -0.1),
                (0.8, invalid, 0.026, 0.6, 0.0),
                (0.8, -0.1, invalid, 0.6, -0.1),
                (0.8, -0.1, 0.026, invalid, -0.1),
            ] {
                let mut check = false;
                assert_eq!(pnjlim(false, &mut check, v, old, vt, crit), expected);
                assert!(check);
            }
        }
        for vt in [0.0, -0.026] {
            let mut check = false;
            assert_eq!(pnjlim(false, &mut check, 0.8, -0.1, vt, 0.6), -0.1);
            assert!(check);
        }
        for (v, expected, limited) in [(0.0, 0.0, false), (-0.2, -0.2, false), (-2.0, -1.2, true)] {
            let mut check = false;
            assert_eq!(pnjlim(false, &mut check, v, -0.1, 0.026, -3.0), expected);
            assert_eq!(check, limited);
        }
    }

    #[test]
    fn pnjlim_returns_fallback_on_overflow() {
        for old in [-0.1, 0.1] {
            let mut check = false;
            assert_eq!(pnjlim(false, &mut check, f64::MAX, old, 0.026, 0.6), old);
            assert!(check);
        }
    }
}
