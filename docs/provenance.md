# Zams source and result provenance

Record the source revision, `zams --version`, `rustc --version`, host,
command line and thread count with each run. The [workspace lockfile](../Cargo.lock)
and [standalone bridge lockfile](../tests_icarus_vpi/solver_bridge/Cargo.lock)
pin Rust dependencies. [Public CI](../.github/workflows/public-ci.yml) uses
Rust 1.100.0 on Ubuntu 24.04 and Windows x64 (`windows-latest` with MSVC and
MSYS2 Icarus Verilog). Record the versions of Icarus and
Verilator installed by the runner when comparing timings or waveforms.

## Base toolchain

> **Note:** No prebuilt OSDI model archive is published on GitHub Releases yet. Use the Linux x86_64 source setup below to build `psp103.osdi` and `bsim4_ecl.osdi` locally (or supply your own trusted archive via `zams pdk install --from-archive`).

On Linux x86_64, use a writable directory for the external bundle. Setup uses
Bash, curl, tar, Git, SHA-256 tools, OpenVAF's LLVM runtime, a C toolchain with
an ELF linker, make, readline development headers and Python 3.9 or newer.

```sh
export ZAMS_OSDI_DIR="$PWD/third_party/osdi"
./scripts/setup_osdi_toolchain.sh
./scripts/setup_osdi_toolchain.sh --check-only
```

See [third-party notices](../THIRD_PARTY_NOTICES.md) for the model and
tool licenses. Only load [trusted bundles](../SECURITY.md).

| Input | Local use |
| --- | --- |
| OpenVAF-Reloaded `v24.0.2mob` and IHP Open-PDK `e73adb4045731ddec21634146d536380057f6a26` | Compile `osdi/psp103.osdi` and `osdi/psp103_nqs.osdi` for SG13G2. |
| ngspice-47 | Build the reference simulator with KLU, OSDI and XSPICE under `local/bin`. Keep the archive for offline model builds. |
| Berkeley BSIM4 4.8.3 in the ngspice archive | The [adapter builder](../crates/zams-osdi/pdk/prepare_bsim4_ecl.py) verifies [individual source hashes](../crates/zams-osdi/pdk/bsim4_ecl.sha256), adapts the C sources in a temporary directory and writes `osdi/bsim4_ecl.osdi`. |

### Pinned toolchain inputs

Setup checks downloaded and cached archives, the OpenVAF executable and the
OSDI 0.4 header against [osdi-inputs.sha256](../scripts/osdi-inputs.sha256).
That file also pins the selected IHP sources and model cards. Paths below
are relative to `ZAMS_OSDI_DIR`.

| Input | SHA-256 |
| --- | --- |
| `tarballs/openvaf-r-v24.0.2mob-linux-x86_64.tar.gz` | `b12b7b1726d103e18c2588c3a1f91f8475cf03df8a3bde14d919797d221e3110` |
| `bin/openvaf-r` | `ca1037be094cbfecb1249a1f220c9c390bc265015dd177ec27800ed365d6ef3a` |
| `tarballs/ngspice-47.tar.gz` | `894e649651f1838a14095e5a5439e7d3aa63e87ede14d283173fda4fcdef675f` |
| `osdi.h` | `0f3eeb9ef3c9f0bea9b3c59f34c632555e2367f6e28722e219d8c3f1d655a16f` |

### PSP103 reference build and ABI

The original verification host ran Ubuntu 24.04.5 LTS on x86_64 under WSL2
with `libLLVM.so.18.1`. OpenVAF compiled IHP SG13G2 PSP103 103.8.2 with
`--target_cpu generic`. The following SHA-256 values identify the reference
outputs. Local builds can vary with the host toolchain.

| Reference output | SHA-256 |
| --- | --- |
| `local/bin/ngspice` | `0069c08054d4061a5ab973fa620095b4e059d5c6a3cf6eeaa34a8d2b1e0ae0c8` |
| `osdi/psp103.osdi` | `8234100d42604e8848c72149506b360ff39249c2d190ed4fb402f0d45e5aad48` |
| `osdi/psp103_nqs.osdi` | `7a6bff2a6449f52593fa38b12f1d3adf35e56b0440693ba5b10992b74d371f25` |

The x86_64 SysV C probe measured an 8-byte alignment for `OsdiDescriptor`.
The OSDI 0.4 libraries export `OSDI_DESCRIPTOR_SIZE = 360`, the stride in
bytes between entries in `OSDI_DESCRIPTORS`. OSDI 0.3 used 240 bytes and
omitted the size symbol. Field offsets through `load_jacobian_tran` at byte
232 agree across versions, but the 0.4 `load_noise` callback drops the fifth
argument. The reference run used ngspice-47 because Ubuntu's ngspice 42
supported only OSDI 0.3.

| Model | Nodes (terminal + internal) | Collapsible | Jacobian entries (resistive / reactive) | Parameters (instance) | Opvars | States | Instance / model bytes |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `PSP103VA` | 13 (4 + 9) | 7 | 56 (53 / 33) | 888 (35) | 236 | 0 | 7168 / 7160 |
| `PSPNQS103VA` | 49 (4 + 45) | 7 | 272 (233 / 114) | 891 (35) | 237 | 0 | 11720 / 7176 |

The reference `psp103.osdi` had no `DT_NEEDED` entries and left math symbols
including `log`, `exp` and `pow` unresolved. On Linux the loader makes
`libm.so.6` globally available with `RTLD_GLOBAL` before loading the model
with `RTLD_NOW`.

To repeat the descriptor measurements, run the C probe from the archived
bundle. The base setup builds the models but omits the probe.

```sh
(cd "$ZAMS_OSDI_DIR" && ./abi/osdi_abi_probe_04 osdi/psp103.osdi osdi/psp103_nqs.osdi)
```

### Phase 1 smoke tests

The archived ngspice-47 run measured 0.613125 V at 1 ns in
`decks/res_smoke.sp`. For the 1.2 V SG13G2 inverter with a 10 fF load,
`decks/ihp_inv_smoke.sp` and `decks/ihp_inv_flat.sp` produced bit-identical
operating points, DC sweeps and transient measurements. The fall and rise
times were 56.8654 ps and 52.3807 ps. The flattened `mos_tt` cards preserve
full precision for the tested geometry only (0.5 µm NMOS and 1 µm PMOS,
both 0.13 µm long). Run each archived deck with `ngspice -b` to reproduce
the comparison.

## Additional inputs for live checks

The base setup does not generate the archived decks or a SKY130 installation.
Choose the inputs for the check you want to run.

- **Release checks.** Point `ZAMS_OSDI_DIR` at a complete base toolchain
  with the two-kit certification inputs below and the archived files
  `decks/ihp_sg13g2_lv_flat.mod`, `oracle/decks/psp103_inv_tran_0p5ps.sp`
  and its include `oracle/models/ihp_sg13g2_lv_flat_tt.mod`. With the Cargo
  cache populated, `./scripts/check_release.sh` checks these inputs before
  running the workspace, live CLI and transient tests, PDK certification
  and verification of the published benchmark files.
- **Two-kit benchmark.** Supply a trusted certification bundle with
  `pdk_manifest.json`, SG13G2 and SKY130 cards under `pdk_models/`, PSP103,
  Berkeley BSIM4 or its offline build inputs, and ngspice-47 with KLU.
  See the [corpus](../crates/zams-cli/tests/silicon_corpus/README.md) for
  the selected cells, grids and tolerances.

## v0.6.0 open-PDK qualification

Use an absolute `ZAMS_OSDI_DIR` pointing to a trusted certification bundle.
Keep the pinned `osdi.h` and `tarballs/ngspice-47.tar.gz` for the independent
Berkeley build. Include the reference decks, models and OSDI libraries for
MOS1, PSP103, ring11 and the limiting diode, plus the 1k MOS chain deck and
`oracle/golden/psp103_1kmos_bench.json`. Use a separate clean copy if the
original installation contains `osdi/bsim4.osdi` or its legacy Verilog-A
model source tree.

Run on an idle host so the chain timing checks have dedicated CPU time.
The switch enables the solver tests and makes missing inputs and legacy
artifacts fatal. The manual ignored benchmarks remain available separately.

```sh
ZAMS_REQUIRE_PDK_BUNDLES=1 cargo test --offline --locked --release \
  -p zams-cli --test pdk_certification \
  -p zams-solve --test bsim4_ecl --test kt4a_kt4_osdi --test kt6_tral_exact \
  -- --exact rf::sky130_lna noise::tier2_berkeley_offline tier2_rollback \
  tier2_gate1_chain --nocapture
```

Require four passing tests. Lines beginning with `TIER2 check=` report the
bundle scan, maximum absolute SKY130 NF error (limit 0.05 dB), Berkeley DC
point count, rollback hashes and chain timings. Each rollback deck must
match at depths 1, 8 and 64 with both 1 and 20 workers. The chain compares
complete trajectories with TRAL off and on against the corresponding
single-worker runs and times both modes against live ngspice-47 KLU.

## Published evidence

With a populated Cargo cache, run `./scripts/zams-bench.sh --verify` to
check the recorded files without downloading models. [status.json](status.json)
contains case results and input hashes. [timings.json](timings.json) contains
host-dependent measurements. [status.sha256](status.sha256) covers both
files and the [report](status.md). This checks file integrity only.

To repeat the simulations with the two-kit bundle, use
`./scripts/zams-bench.sh --warmup 1 --repeats 3 --out target/bench --format json`, then
`./scripts/zams-bench.sh --out target/bench --verify`. Compare input hashes
and [measurement limits](limits.md) before comparing numbers.
