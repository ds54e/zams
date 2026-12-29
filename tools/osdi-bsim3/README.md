# BSIM3 OSDI builder and parity check

Builds two four-terminal, quasi-static OSDI 0.4 libraries outside Cargo.
The UC Berkeley BSIM Research Group developed the models. The default
builder compiles their C implementations from the same ngspice-47 archive
pinned by [setup_osdi_toolchain.sh](../../scripts/setup_osdi_toolchain.sh).

| Native device directory | Fixed revision | Descriptor and filename |
| --- | --- | --- |
| `bsim3v32` | 3.2.4 | `bsim3v32.osdi` |
| `bsim3` | 3.3.0 | `bsim3v3.osdi` |

## Build on Linux

Use Bash, Python 3.9+, a C11 compiler (`CC`, default `cc`) and an ELF linker.
For a read-only toolchain cache, choose a private output directory. Run
from the repository root with `ZAMS_OSDI_DIR` pointing at the bundle root.

```sh
out=$(mktemp -d)
tools/osdi-bsim3/build.sh --offline --out-dir "$out"
tools/osdi-bsim3/parity.py --osdi-dir "$out" --zams /path/to/zams \
  --ngspice "$ZAMS_OSDI_DIR/bin/ngspice"
```

The bundle root defaults to `third_party/osdi`. The builder reads
`tarballs/ngspice-47.tar.gz` there and writes to its `osdi/` subdirectory
unless overridden. Set `--cache-dir DIR` to point directly at a directory
of tarballs. Omit `--offline` to download a missing archive. A mismatched
cache entry always stops the build.

[PIN.json](PIN.json) records the release, [source commit](https://github.com/imr/ngspice/tree/a80f6e3e95d51534905b1f23410a951802666656/src/spicelib/devices),
archive digest, model terms, ngspice licensing document and OSDI header.
The builder verifies the entire archive and both copies of
`B3TERMS_OF_USE` before compilation. It stages both libraries first,
writes per-library `.osdi.sha256` files and leaves identical files in place.
Keep `LICENSES/bsim3/` with the outputs. It includes the source pin,
copyright notices, Berkeley terms and ngspice COPYING. Review these
before redistribution. The build leaves the workspace release manifest
and its approved input list unchanged. Reproduce binaries with the same
host target, compiler, linker and inputs.

## Model scope

The adapter uses the pinned device setup, temperature, current, charge,
AC and noise routines. Per-instance data includes the temperature-adjusted
model and geometry. Zams owns time integration and sums collapsed nodes.
The adapter evaluates the small-signal matrix at one radian per second to
separate the current and charge Jacobians. It corrects one slope in both
scratch trees. When the forward body-bias clamp selects Vbs, its derivative
is one. Keeping the discarded branch's slope fails Zams' reverse-mode
finite-difference charge check.

Use four D/G/S/B terminals with `level=49 version=3.2.4` or
`level=49 version=3.3.0` and the matching library. Revision selection
belongs to the host. The adapter rejects nonzero NQS and ACM, supports
`noimod=1..4` for 3.2.4 and `1..6` for 3.3.0, and relies on host Newton
stepping without device voltage limiting. Check convergence on new cards.
No upstream model source, compiled library or release approval is bundled.

## What parity measures

The reference runs native level 49 devices in ngspice-47 with startup
files disabled. The candidate runs Zams with one explicit library at a
time. These paths share Berkeley equations, so this tests the adapter,
revision selection, simulator stamping and solvers. It cannot independently
validate the physical equations.

Every Zams case runs with `--threads 1` and `--threads 4`. All numeric
CSV cells, including the sample axis, must round-trip to identical binary64
bits. This checks the two worker budgets even when a small solve runs
serially. The ngspice comparison allows absolute error plus one part per
million of the reference magnitude, except for the absolute-only waveform
limit. Missing samples, non-finite values and wrong descriptors fail.

| Domain | Samples at 27 °C | Absolute allowance |
| --- | --- | --- |
| DC | Id vs Vgs and Vds, 0 to 1.8 V in 0.1 V steps | 1e-14 A |
| CV | Cgg, Cgs, Cgd from gate susceptance under separate unit G/S/D drives at three biases, 1 kHz to 1 MHz | 1e-20 F |
| AC | gm and gds from real drain current under unit gate and drain drives | 1e-13 S |
| Transient | Loaded CMOS inverter and pulse-started three-stage ring, 10 ps grid, linearly interpolated reference, required crossings | 200 µV |
| Noise | Drain-current thermal, flicker and total PSD at each decade from 1 Hz to 1 GHz | 0 A²/Hz |

Noise uses `noimod=2` and a noiseless 1 Ω current-controlled voltage
source. Squaring ngspice's amplitude density gives the PSD. A second run
with zero trap densities isolates thermal noise. Subtraction gives flicker
noise, and each component must be positive. An additional 3.3.0 deck uses
`noimod=6` at Vds = 0.1 V and `lintnoi=100n` to probe the linear-region
thermal correction and effective noise length.

## Optional OpenVAF inputs and offline tests

To compile a separately reviewed Verilog-A pair, pass
`build.sh --offline --va-pin /path/to/PIN.json --out-dir "$out"`.
Select OpenVAF-Reloaded with `OPENVAF_BIN` or use the bundle's
`bin/openvaf-r` or PATH. The compiler runs with `--target_cpu generic`.
The supplied trusted JSON must contain a `repository`, a 40-hex
`commit`, `versions` mapping each descriptor name to its exact revision
above, and `files` mapping relative paths to SHA-256 digests. Include
`LICENSE`, `NOTICE`, `bsim3v32/bsim3v32.va`, `bsim3v3/bsim3v3.va`
and every local include under the two model directories. Each root must
declare its matching module. Only pinned files are staged. Use a separate
output directory for each source family.

Run `python3 -B tools/osdi-bsim3/test_bsim3.py -v` without network access.
Setting `OPENVAF_BIN` enables a double build of two synthetic resistor
modules in temporary directories. This checks the Verilog-A build path.
Only `parity.py` tests the real models.
