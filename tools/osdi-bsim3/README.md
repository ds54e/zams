# BSIM3 OSDI builder and parity check

Builds two four-terminal, quasi-static OSDI 0.4 libraries outside Cargo.
The UC Berkeley BSIM Research Group developed the models. The default
builder compiles their C implementations from the same ngspice-47 archive
pinned by [setup_osdi_toolchain.sh](../../scripts/setup_osdi_toolchain.sh).

| Native device directory | Upstream tree | Descriptor and filename |
| --- | --- | --- |
| `bsim3v32` | 3.2.4 | `bsim3v32.osdi` |
| `bsim3` | 3.3.0 | `bsim3v3.osdi` |

## Reproduce the Linux x86-64 build

Use Bash, Python 3.9+ and the [pinned toolchain](PIN.json). The reference
build used AlmaLinux 9 with GCC 11.5.0-17, binutils 2.35.2-72 and glibc
2.34-290. The builder checks SHA-256 for GCC, cc1, collect2, assembler,
linker and both finished libraries. `CC` can select another path to the
same GCC binary. A different toolchain or output digest stops the build.

Keep all Berkeley sources, generated files and libraries outside the
Apache-2.0 checkout. Set `WORK` to a separate private directory. From
the checkout root, with an existing toolchain cache and Zams on PATH, run

```sh
export WORK="$(mktemp -d)"
mkdir "$WORK/tarballs"
cp "$ZAMS_OSDI_DIR/tarballs/ngspice-47.tar.gz" "$WORK/tarballs/"
tools/osdi-bsim3/build.sh --offline
tools/osdi-bsim3/parity.py --ngspice "$ZAMS_OSDI_DIR/bin/ngspice"
```

Omit `--offline` to fetch a missing archive. A mismatched cache entry
always stops the build. The cache and output default to `$WORK/tarballs`
and `$WORK/osdi`. Overrides via `--cache-dir` and `--out-dir` must stay
inside `WORK`, including after resolving links. All compiler scratch files
go under `WORK`. The builder sets the epoch to zero, ignores ambient
compiler flags and targets `-march=x86-64 -mtune=generic` with fast math,
FP contraction and tree vectorization disabled. Before publishing either
library it checks ELF architecture and disassembly with `objdump` and
rejects vector math or finite-only imports with `nm -D` and `objdump -T`.

[PIN.json](PIN.json) also records the [source commit](https://github.com/imr/ngspice/tree/a80f6e3e95d51534905b1f23410a951802666656/src/spicelib/devices),
release archive, model terms, ngspice licensing document and OSDI header.
The builder verifies the archive, both copies of `B3TERMS_OF_USE`, COPYING
and the header. Keep the `.osdi.sha256` sidecars and `LICENSES/bsim3/`
with the outputs. The latter includes the pin, copyright notices,
Berkeley terms and ngspice COPYING. Both models use `LicenseRef-BSIM3v3`
in a `zams.osdi-bundle/2` host manifest. The build leaves release manifests
and approved inputs unchanged.

## Model scope

The adapter uses the pinned device setup, temperature, current, charge,
AC and noise routines. Per-instance data includes the temperature-adjusted
model and geometry. Zams owns time integration and sums collapsed nodes.
The adapter evaluates the small-signal matrix at one radian per second to
separate the current and charge Jacobians. It corrects one slope in both
scratch trees. When the forward body-bias clamp selects Vbs, its derivative
is one. Keeping the discarded branch's slope fails Zams' reverse-mode
finite-difference charge check.

Use four D/G/S/B terminals and `level=49`. Zams routes `version=3.2`
through `bsim3v32` and passes the patch string to Berkeley setup. The
3.2 tree distinguishes 3.2, 3.2.2, 3.2.3 and 3.2.4. Use `bsim3v3` for
3.3.0. The adapter rejects nonzero NQS and ACM, supports
`noimod=1..4` for 3.2.4 and `1..6` for 3.3.0, and relies on host Newton
stepping without device voltage limiting. Check convergence on new cards.
No upstream model source, compiled library or release approval is bundled.

## What parity measures

The reference runs native level 49 devices in ngspice-47 with startup
files disabled. The candidate runs Zams with one explicit library at a
time. These paths share Berkeley equations, so this tests the adapter,
revision selection, simulator stamping and solvers. It cannot independently
validate the physical equations.

Each `parity.py` case runs with 1, 4 and 8 workers. All numeric
CSV cells, including the sample axis, must round-trip to identical binary64
bits. This checks all three worker budgets even when a small solve runs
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

## SKY130 special cells

Point `DATA` at the staged `oss-spice-bench` directory containing `sky130A`.
The gate uses only the [eight SHA-256 pins](SKY130.json) from
`manifest-freeze-v0.1`. No download or full kit installation is needed.

```sh
tools/osdi-bsim3/sky130.py --data "$DATA" --zams "$ZAMS" --ngspice "$NGSPICE"
```

The script uses the unmodified `special_nfet_pass`, `special_nfet_latch`
and `special_pfet_pass` subcircuits at TT, 27 °C, with mismatch disabled
and `scale=1u`. It selects the relevant corner and invariant assignments.
The two PFET bins have disjoint length ranges. All four bins get gate
and drain sweeps, reverse operation, body bias and probes on each L/W
edge, 0.25 nm to either side and 1.25 nm outside. The gate checks
Zams' selected model against ngspice's reported bounds and requires
specific bin errors from both simulators for out-of-range points.

* Id, Ig, Is and Ib are currents into the device, measured with independent
  terminal voltage sources.
* Cgg, Cgd and Cgs include overlap. Each uses gate susceptance at 1 MHz
  with a unit gate, drain or source drive and all other pins AC grounded.
  Mutual capacitances use the opposite sign to the diagonal.
* `qg_terminal`, `qd_terminal`, `qs_terminal` and `qb_terminal` expose
  the signed OSDI charge rows. The oracle reads Qg, Qd and Qb at OP,
  applies PMOS polarity and obtains Qs by charge conservation.

Each comparison requires `abs(Zams - reference) <= 0.005 * abs(reference) + floor`
with a floor of 1 fA, 1 aF or 1 aC. The script writes per-point values,
limits, the symbol audit and thread hashes to `$WORK/sky130.json`. A
loaded inverter using the two pass devices must switch and produce
bit-identical DC and transient samples at 1, 4 and 8 workers.

## Optional OpenVAF inputs and offline tests

To compile a separately reviewed Verilog-A pair, pass
`build.sh --offline --va-pin "$WORK/va/PIN.json" --out-dir "$WORK/va-out"`.
Select the pinned OpenVAF-Reloaded binary with `OPENVAF_BIN` or use
`$WORK/bin/openvaf-r` or PATH. The compiler targets generic x86-64.
If the host lacks a compatible glibc and LLVM 18, `OPENVAF_RUNTIME`
can point to a private runtime directory containing the pinned loader,
LLVM and their dependencies.
The supplied trusted JSON must contain a `repository`, a 40-hex
`commit`, `versions` mapping each descriptor name to its exact revision
above, and `files` mapping relative paths to SHA-256 digests. Include
`LICENSE`, `NOTICE`, `bsim3v32/bsim3v32.va`, `bsim3v3/bsim3v3.va`
and every local include under the two model directories. Each root must
declare its matching module. Only pinned files are staged. Use a separate
output directory for each source family.

Run `python3 -B tools/osdi-bsim3/test_bsim3.py -v` without network access.
The seeded `$WORK/tarballs` enables two native builds in independent
directories. Setting `OPENVAF_BIN` also enables a double build of two
synthetic resistor modules to exercise the Verilog-A path.
