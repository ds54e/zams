//! Noise-analysis requirements shared by the solver and external device bindings.
use std::cell::Cell;

/// Static spectral support of a device law over all operating points.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum NoiseCapability {
    /// The binding cannot certify its noise processes.
    #[default]
    Unknown,
    /// All processes are white, including a law with no noise sources.
    WhiteOnly,
    /// The law declares at least one colored process.
    Colored,
}

thread_local! {
    static WHITE_ONLY: Cell<Option<&'static str>> = const { Cell::new(None) };
    static DECLARATION: Cell<Option<NoiseCapability>> = const { Cell::new(None) };
}

/// Read a static declaration through a synchronous legacy binding. Merely
/// returning an empty source list supplies no evidence about other biases.
pub fn query_declaration<T, E>(read: impl FnOnce() -> Result<T, E>) -> NoiseCapability {
    struct Restore(Option<NoiseCapability>);
    impl Drop for Restore {
        fn drop(&mut self) {
            DECLARATION.set(self.0);
        }
    }
    let _restore = Restore(DECLARATION.replace(Some(NoiseCapability::Unknown)));
    if read().is_ok() {
        DECLARATION.get().unwrap()
    } else {
        NoiseCapability::Unknown
    }
}

/// During a declaration query, return the law's metadata to the caller
/// and tell the binding to finish before evaluating any noise powers.
pub fn report_declaration(capability: NoiseCapability) -> bool {
    if DECLARATION.get().is_none() {
        return false;
    }
    DECLARATION.set(Some(capability));
    true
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn missing_and_failed_declarations_stay_unknown() {
        let capability = query_declaration(|| {
            assert!(report_declaration(NoiseCapability::Colored));
            assert_eq!(
                query_declaration(|| Ok::<_, ()>(vec![0.])),
                NoiseCapability::Unknown
            );
            assert_eq!(
                query_declaration(|| {
                    report_declaration(NoiseCapability::WhiteOnly);
                    Err::<(), _>(())
                }),
                NoiseCapability::Unknown
            );
            Ok::<_, ()>(())
        });
        assert_eq!(capability, NoiseCapability::Colored);
        assert!(!report_declaration(NoiseCapability::WhiteOnly));
    }
}
