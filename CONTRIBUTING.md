# Contributing to Zams

Use [GitHub Discussions](https://github.com/ds54e/zams/discussions) (`Q&A` for
usage questions, `Ideas` for architecture RFCs and feature proposals, and
`General` for benchmark methodology and broader discussion). Use
[GitHub Issues](https://github.com/ds54e/zams/issues) for reproducible bugs,
numerical regressions, and targeted feature requests.

For a simulation bug, share the smallest redistributable deck that shows the
problem. Include the command, `zams --version`, host, model versions, expected
and observed values with units, and the first point where they diverge. For a
timing issue, include the simulator version, tick size and synchronization
mode. Replace proprietary models with a small equivalent circuit where possible.
Use [private reporting](SECURITY.md) for security concerns.

## Run a focused check

Public CI runs on Ubuntu 24.04 (`x86_64` and `aarch64`), macOS 15 (ARM64), and Windows (`x86_64`) with Rust 1.100.0, GCC/MSVC, Icarus Verilog, Verilator and zlib development headers. On Unix the FST tests compile the vendored GTKWave reader with `cc` and zlib. They run independently of Verilator. From the repository root, start with the docs check and CLI workflow tests or substitute the crate and test target you changed.

```sh
./scripts/check_docs.sh
rustup toolchain install 1.100.0 --profile minimal --component clippy,rustfmt
cargo +1.100.0 fetch --locked
cargo +1.100.0 fmt --all -- --check
cargo +1.100.0 clippy --offline --locked -p zams-cli --all-targets -- -D warnings
cargo +1.100.0 test --offline --locked -p zams-cli --test workflow
```

The [docs gate](docs/verification.md#static-checks) uses Bash, Git and
Python 3.9 or newer. Stage new guides and link them under the same heading
in [docs/README.md](docs/README.md).
Check flags with `zams <cmd> --help` and the relevant mode's help. Set
`ZAMS_BIN` to the matching release executable to compare the full
[help transcript](docs/cli-help.txt) and run the examples in a temporary
directory. Icarus or Xezim enables the Norton divider check.

For scheduler or solver bridge changes, run
`KT5B_TARGET_DIR="$PWD/target" ./tests_icarus_vpi/run_kt5b.sh` with the
same Rust toolchain active. Compare the trajectory and event hashes with
[the reference runs](tests_icarus_vpi/RESULTS.md).

The [public workflow](.github/workflows/public-ci.yml) runs without a PDK.
Tests that use external models may skip when the bundle is absent. Report
which live checks you ran and which inputs you used. See
[bundle requirements](docs/pdk.md#base-toolchain) before setting `ZAMS_OSDI_DIR`.

## Open a pull request

- Use Zams for the project name in prose and headings, lowercase `zams` for
  the CLI, crates, URLs and JSON keys, and `ZAMS_*` for environment variables.
- Describe the behavior change and include a regression test. For numerical
  changes, explain the reference, error measure and tolerance. Include the
  seed and thread count for statistical or parallel results.
- Keep generated libraries, caches, waveforms and private decks out of the
  patch. Include attribution and license terms for new third-party material.
- List the checks you ran and update affected examples or
  [documented limits](docs/limits.md). The project uses [Apache-2.0](LICENSE)
  with [third-party notices](THIRD_PARTY_NOTICES.md).
- Before starting on an issue, check for the `fixed-pending-release` label (a
  quick comment helps avoid duplicate work too).
- Releases land on `main` as single snapshots, so accepted pull requests are
  credited via `Co-authored-by:` and [CHANGELOG.md](CHANGELOG.md) and closed
  with a link to the release.
- AI-assisted patches are welcome—just note the tool used, run the checks
  yourself, and keep all code cleanroom Apache-2.0.
