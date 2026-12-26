# Deterministic math for PSP103 and BSIM4

This cdylib supplies the seven unversioned binary64 C functions imported by
OpenVAF's PSP103 and BSIM4 OSDI models (`exp`, `exp2`, `floor`, `log`, `pow`,
plus `atan` and `log1p` for BSIM4). On Linux, build it from the workspace root
and opt in when launching the OSDI host. This example uses the default Cargo
target directory and the StrongARM deck from a local OSDI bundle.

```sh
cargo build --offline --release -p zams-detmath
LD_PRELOAD="$PWD/target/release/libzams_detmath.so" zams sim \
    --netlist "$ZAMS_OSDI_DIR/oracle/kt5/kt5_comp_sensitivity.sp"
```

With a custom Cargo target directory, use the absolute path to the shared library
in its release directory. For an embedding application, call
`dlopen(path, RTLD_NOW | RTLD_GLOBAL)` before making `libm.so.6` global, keep
the handle alive, then load the model. If the host links libm at startup, use
`LD_PRELOAD` to establish the symbol order before the host starts.

On Windows x64 MSVC, the same Cargo build produces `zams_detmath.dll`.
Callers can resolve `exp`, `exp2`, `floor`, `log`, `pow`, `atan` and `log1p`
by name from its handle. Loading the DLL does not redirect existing Windows
CRT imports.

The kernels assume IEEE 754 round-to-nearest, ties-to-even with gradual underflow.
They return canonical quiet NaNs and preserve signed zeros where required. The
contract covers return values. C `errno` and floating-point exception flags are
outside that contract.

The exponential, logarithm and power kernels are adapted from the portable Rust
implementations in rust-lang/libm 0.2.16 (commit
`dfd2203a4d6110820ad7bb65cafe1bf331a03a3d`). Their coefficients, tables and
source notices are included here alongside [the upstream license](LICENSE-libm.txt).
The crate has no Cargo dependencies.

## Offline verification

`cargo test --offline -p zams-detmath` checks high-precision reference
values and compares the kernels with host math across binary64 exponent fields,
exponential range-reduction boundaries, and all 256 `exp2` table midpoints.
The unit sweeps allow one ULP for finite nonzero results of the same sign.
Tests check `floor`, signed zeros, infinities, and canonical NaN payloads bit
for bit.

Run `cargo test --offline -p zams-detmath --test v0490_detmath_edge_cases -- --nocapture`
to see the maximum ULP distance on each dense grid. These comparisons allow
two ULP for variation in host math. For example, at the negative `log1p`
reduction boundary a host result can differ from MPFR by two ULP. Fixed
256-bit MPFR vectors independently check accuracy within one ULP and the
exact transitions to zero and infinity. No MPFR installation is required.

The `pow` regressions cover three rounding defects. A lost product tail near
one was amplified by large exponents. At the output limits, rounding the
exponent could erase the distinction between zero and the least subnormal
or between the largest finite result and infinity. For small fractional
exponents, double rounding could reverse the order of adjacent bases.
The tests also pin ordinary results from the `106c1645` preload library.

On Linux with glibc the suite also compiles a small C consumer with
the same unresolved imports as PSP103. The test loads the cdylib and system libm
in order, checks the consumer's calls against system libm, and compares output
hashes from fresh processes with 1 and 20 threads. A C compiler is required.

On Windows x64 MSVC, `cargo test --offline -p zams-detmath --test exports`
builds both DLL variants and uses 64-bit Python 3 (`python` on PATH) to call
the exports directly. It checks signed zeros and subnormal results bit for
bit on 1 and 20 threads, including the call totals when counters are enabled.

The optional `call-counts` feature exports
`uint64_t zams_detmath_calls(uint32_t index)`. Indices 0 through 6 correspond to
`exp`, `exp2`, `floor`, `log`, `pow`, `atan` and `log1p`. The loader test uses
counter deltas to verify each function's binding.

When `third_party/osdi/osdi/psp103.osdi` is present, the suite also starts a
libm-linked host with `LD_PRELOAD`, initializes `PSP103VA` with junctions enabled,
and checks drain current at gate biases of 0 V and 1.2 V. It checks the loader
trace and requires a positive call-count delta for each of the five imports.
Set `ZAMS_OSDI_DIR` to an absolute bundle path to use a different location.

To run both the threaded consumer and real model under Valgrind Memcheck, use
the following command from the workspace root. This test requires the model and
fails on memory errors or leaks of any kind.

```sh
cargo test --offline -p zams-detmath --test preload preload_memcheck -- --ignored --exact
```

With the complete bundle and Python 3, the following command replays its ngspice
decks and checks StrongARM resolve time and Ring11 frequency against system libm
with a 1 ppm tolerance.

```sh
python3 crates/zams-detmath/tests/circuits.py "$ZAMS_OSDI_DIR" \
    target/release/libzams_detmath.so
```
