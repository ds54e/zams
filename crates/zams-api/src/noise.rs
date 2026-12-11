//! Noise-analysis requirements shared by the solver and external device bindings.
use std::cell::Cell;

thread_local! {
    static WHITE_ONLY: Cell<Option<&'static str>> = const { Cell::new(None) };
}

/// Check a device through its synchronous noise callback. IR evaluators behind
/// that callback can reject declared colored processes before evaluating powers.
pub fn with_white_noise_requirement<T>(analysis: &'static str, check: impl FnOnce() -> T) -> T {
    struct Restore(Option<&'static str>);
    impl Drop for Restore {
        fn drop(&mut self) {
            WHITE_ONLY.set(self.0);
        }
    }
    let _restore = Restore(WHITE_ONLY.replace(Some(analysis)));
    check()
}

/// Name of the white-only analysis currently checking this thread's device law.
pub fn white_noise_requirement() -> Option<&'static str> {
    WHITE_ONLY.get()
}
