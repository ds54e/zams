# Zams source and result provenance

Record the source revision, `zams --version`, `rustc --version`, host,
command line and thread count with each run. The [workspace lockfile](../Cargo.lock)
and [standalone bridge lockfile](../tests_icarus_vpi/solver_bridge/Cargo.lock)
pin Rust dependencies. [Public CI](../.github/workflows/public-ci.yml) uses
Rust 1.100.0 on Ubuntu 24.04 and Windows x64 (`windows-latest` with MSVC and
MSYS2 Icarus Verilog). Record the versions of Icarus and
Verilator installed by the runner when comparing timings or waveforms.

## Base toolchain

On Linux x86_64, use a writable directory for the external bundle. Setup uses
Bash, curl, tar, Git, SHA-256 tools, OpenVAF's LLVM runtime, a C toolchain with
an ELF linker, make, readline development headers and Python 3.9 or newer.

```sh
export ZAMS_OSDI_DIR="$PWD/third_party/osdi"
./scripts/setup_osdi_toolchain.sh
./scripts/setup_osdi_toolchain.sh --check-only
```

Setup checks downloaded and cached archives against
[osdi-inputs.sha256](../scripts/osdi-inputs.sha256). It also checks the
OpenVAF executable, the OSDI 0.4 header and selected IHP files. A local
build can vary with the host toolchain. The input checksums do not cover
every generated binary.

| Input | Local use |
| --- | --- |
| OpenVAF-Reloaded `v24.0.2mob` and IHP Open-PDK `e73adb4045731ddec21634146d536380057f6a26` | Compile `osdi/psp103.osdi` and `osdi/psp103_nqs.osdi` for SG13G2. |
| ngspice-47 | Build the reference simulator with KLU, OSDI and XSPICE under `local/bin`. Keep the archive for offline model builds. |
| Berkeley BSIM4 4.8.3 in the ngspice archive | The [adapter builder](../crates/zams-osdi/pdk/prepare_bsim4_ecl.py) verifies [individual source hashes](../crates/zams-osdi/pdk/bsim4_ecl.sha256), adapts the C sources in a temporary directory and writes `osdi/bsim4_ecl.osdi`. |

The [toolchain manifest](phase1_toolchain_manifest.md) records the original
ABI measurements. See [third-party notices](../THIRD_PARTY_NOTICES.md)
for the model and tool licenses. Only load [trusted bundles](../SECURITY.md).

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

## v0.5.2 open-PDK qualification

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
