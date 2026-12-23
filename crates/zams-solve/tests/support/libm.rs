// The 1 kHz TICER row norm rounds one ULP lower with glibc 2.34.
// Probe the linked math library, independent of the host distribution.
pub fn legacy_hypot() -> bool {
    std::hint::black_box(0.0028029660925818277_f64).hypot(3.31841452023137e-7)
        == 0.0028029661122250813
}
