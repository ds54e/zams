# Open-PDK models and qualification

## Do this first

1. Use a Linux x86_64 checkout. No prebuilt OSDI archive is published on GitHub Releases yet.
2. Install Bash, curl, tar, Git, SHA-256 tools, the OpenVAF LLVM runtime, a C toolchain with an ELF linker, make, readline development headers and Python 3.9+.
3. Build from source in a writable directory. Setup verifies [pinned inputs](../scripts/osdi-inputs.sha256). Rerun `--check-only` to check files and hashes without downloading.

```sh
export ZAMS_OSDI_DIR="$PWD/third_party/osdi"
./scripts/setup_osdi_toolchain.sh
./scripts/setup_osdi_toolchain.sh --check-only
zams pdk inspect --osdi "$ZAMS_OSDI_DIR/osdi/psp103.osdi"
```

## Base toolchain

The [setup script](../scripts/setup_osdi_toolchain.sh) stages OpenVAF-Reloaded `v24.0.2mob`, IHP Open-PDK revision `e73adb4045731ddec21634146d536380057f6a26`, the OSDI header and ngspice-47. It builds `local/bin/ngspice`, `osdi/psp103.osdi`, `osdi/psp103_nqs.osdi` and `osdi/bsim4_ecl.osdi`. The [Berkeley builder](../crates/zams-osdi/pdk/prepare_bsim4_ecl.py) also checks [source hashes](../crates/zams-osdi/pdk/bsim4_ecl.sha256). Add foundry cards separately for the decks you intend to run.

Load only trusted native libraries. Follow [SECURITY.md](../SECURITY.md) and retain the [third-party notices](../THIRD_PARTY_NOTICES.md). Inspect and simulation load native code. A checksum establishes identity against a trusted digest.

## Installed models

| Input | Command | Dependencies and effect |
| --- | --- | --- |
| Trusted local archive | `zams pdk install --from-archive "$archive" --sha256 "$digest"` | Python-free. Verify archive bytes with Rust SHA-256 and extract with system tar |
| Trusted remote archive | `zams pdk install --url "$url" --sha256 "$digest"` | Python-free. Also needs curl. Supply the digest independently |
| Named kit | `zams pdk install sg13g2 --from "$ZAMS_OSDI_DIR"` | Offline Python staging. Accepts `sg13g2`, `sky130`, `gf180mcu` or `bsim4-ecl` |
| Diagnose | `zams pdk doctor --format json` | Inspect `tools` and `pdks` separately for missing engines, cards or digest failures |

With a trusted archive and its published SHA-256 digest, run
`zams pdk install --from-archive "$archive" --sha256 "$digest"`, then
`zams pdk doctor`. The installer, doctor and simulation use `ZamsPaths`
and `ModelStore` to select the same engines. With default path settings,
each run reads the `current` pointer under `$XDG_DATA_HOME/zams/osdi` (default
`$HOME/.local/share/zams/osdi`) and keeps that generation for the run.
Repeating the install repairs an empty or invalid regular pointer file.
The `current` and `previous` pointers are regular files containing a SHA-256
digest. Switching generations requires no symlink or junction privileges.
Pass `--dest DIR` to install, doctor and rollback to select a different root.

The native archive targets are `linux-x86_64`, `linux-aarch64`, `windows-x86_64` and
`aarch64-apple-darwin`. The macOS archive job requires a separate opt-in
and prebuilt ARM64 models. All platforms use the `.osdi` extension.

Use only trusted native code and obtain the expected digest independently.
The CLI checks the archive SHA-256, member paths, file hashes and host target
before loading each engine in a child process. Install, doctor and rollback
allow five seconds per engine to check the OSDI ABI and expected descriptor.
A child process isolates loader failures but
does not sandbox native code.

Local and URL installs try to cache the verified archive under
`$XDG_CACHE_HOME/zams/osdi/archives/<sha256>`. With `--cache-dir DIR` the
archive goes under `DIR/archives`. If the cache is unavailable, the install
can still succeed. Keep the original archive and digest for offline reinstalls.
The following commands reuse the cached archive, check the installed
generation and restore the preceding generation.

```sh
zams pdk install --offline --sha256 "$digest"
zams pdk doctor --format json
zams pdk rollback
```

Offline mode never runs curl, even with `--url`. Every cache hit goes through
the same checks as a fresh archive. Changing generations saves the old
verified digest in `previous` and atomically replaces `current`. Installing
the active digest again preserves the rollback point. Rollback rechecks the
previous generation without downloading or extracting an archive. If the
current generation fails verification, rollback consumes the previous
generation without saving the damaged one as a new rollback point.

If doctor reports a corrupted generation, repeat the install with the same
trusted archive and digest or roll back to a healthy generation. After checking
the replacement, the CLI moves the damaged directory under
`.zams-quarantine-*/<sha256>` in the install root. It removes the temporary
directory after publishing the repair. If publication fails, it attempts to
restore the original directory and reports the recovery path if that fails.

Doctor accepts `--format text` (default) or `--format json`. For an installed
archive, a failed pointer, integrity or native load check returns a nonzero
exit status and a diagnostic with recovery instructions. JSON consumers
can read `ok`, `models` (including each engine's SHA-256 and ABI), and the
separate `tools` and `pdks` readiness reports. Optional tools and missing
foundry cards do not invalidate a model archive. An explicit `--dest` requires
an active archive in that root. For legacy kit discovery without an archive,
check `ok` in the JSON report even when the inventory command exits successfully.
In the default location, legacy `current` files without an installer lock file
can contain trailing whitespace. Doctor reports a broken legacy pointer in
`current.error` and skips engine loading. Installer-managed pointers must
contain exactly 64 hexadecimal digits.

Archive engines and foundry model cards are separate. Packaged BSIM4 must export `ZAMS_OSDI_EVAL_BATCH_V1`. Leave `ZAMS_OSDI_BATCH` unset for default BSIM4 batching.

Named installation without `--from` looks for `$ZAMS_OSDI_DIR`, then `third_party/osdi` beside the executable or at the checkout root for a local Cargo build. Supply a full bundle for cards. Named objects live under `$ZAMS_CACHE_DIR/pdk` or `$XDG_CACHE_HOME/zams/osdi/pdk`, normally `~/.cache/zams/osdi/pdk`. Use absolute paths for `ZAMS_OSDI_DIR`, `ZAMS_CACHE_DIR`, `ZAMS_SKY130_MODELS` and `ZAMS_OPENVAF_BIN`. Remove a stale override when selecting an installed archive.

### Offline checksum sidecars

- For a prebuilt library in `osdi/` or at bundle root, supply a root `pdk_manifest.json` with exactly one matching `osdi_libraries` entry (`file` basename and `sha256`), or an adjacent `<model>.osdi.sha256` containing just 64 hexadecimal digits. If both exist, both must match.
- Distribute cached Berkeley libraries with `bsim4_ecl.osdi.sources.sha256` beside them. The digest covers the adapter C file, shim header, preparation script and upstream hash list. A mismatch triggers an offline rebuild even with preserved timestamps. Older bundles fall back to checkout timestamps and any prior source digest cached for identical library bytes.
- Rebuilding BSIM4 requires Python 3.9+, a C99 compiler, ELF linker, pinned `osdi.h` and `tarballs/ngspice-47.tar.gz` on Linux. For SG13G2 the offline builder verifies OpenVAF-R, `psp103.va` and its includes against the embedded `osdi-inputs.sha256` before cache reuse or compilation.

## Bind cards and engines

| Kit | Deck selection | Engine and scope |
| --- | --- | --- |
| SKY130 | `.lib sky130 tt` | `bsim4_ecl.osdi` for nfet_01v8 and pfet_01v8. Use `.options scale=1u` for dimensions given in micrometres |
| GF180MCU | `.lib gf180mcu typical` | `bsim4_ecl.osdi` for binned 3.3 V MOS |
| IHP SG13G2 | `.lib sg13g2 mos_tt` | `psp103.osdi`, PSP103VA. Check channel `ids` versus terminal `ide` |
| ISHI-kai OpenRule1um | External NMOS/PMOS cards with `LEVEL=8` | Supply `bsim3v3.osdi` separately. [Illustrative inverter](../examples/xschem/openrule1um_bsim3v3_inv.spice) |

`$PDK_ROOT` points to the PDK installation and `$PDK` names the kit. For example, `.lib "$PDK_ROOT/$PDK/libs.tech/ngspice/sky130.lib.spice" tt` selects local cards. Local files take precedence over kit shortcuts. Explicit `--osdi FILE` or deck `pre_osdi` takes precedence over automatic engine selection. Use `zams pdk inspect --osdi FILE` to list native outputs and `zams op --netlist FILE --op-info` to check the actual binding. For Verilog-AMS see [connectrules](cosim.md#verilog-ams-connectrules-and-cycle-checks).

## Qualification

The v0.12.0 three-PDK comparison passed **720/720** with zero skips against pinned ngspice-47 and 0 ULP between 1T and 4T. It measures simulator agreement. It provides no measured silicon or foundry sign-off.

- [450 primitive cases](../crates/zams-cli/tests/v012_pdk_matrix.rs) cover ten benches per kit × five process corners × −40, 27 and 125 °C. Supplies are 1.8 V, 3.3 V and 1.2 V respectively for SKY130, GF180MCU and SG13G2. [270 design cases](../crates/zams-cli/tests/v012_public_designs.rs) complete the comparison.
- For live primitive replay provide `ZAMS_TIER3_DIR` containing `pdks/`, a complete `ZAMS_OSDI_DIR` with native libraries and [matching inputs](../crates/zams-cli/tests/v012_pdk_matrix/goldens.json). Run `python3 scripts/pdk_diff.py --verify`. Omitting `--verify` regenerates references.
- The [18-deck offline smoke pack](../tests/pdk_qual/tier_a_manifest.json) uses built-in devices only. Run the command below from the repository root. Expect 18 PASS cases, a 1 µV voltage bound and identical CSV hashes for both worker counts. Inspect [check status](cli.md#output-schemas-and-exits) for missing evidence.

```sh
zams check --manifest tests/pdk_qual/tier_a_manifest.json --determinism-threads 1,4 --json
```

### Real-circuit corpus

The [12 original circuit decks](../tests/real_circuits/README.md) cover the three kits, OpenRule1um and extracted RC examples. Run `cargo test --offline --locked -p zams-cli --test v014_real_corpus` for local MOS1 models. With `ZAMS_REQUIRE_PDK_BUNDLES=1` supply external models and ngspice-47 for live checks. The [historical corpus](../crates/zams-cli/tests/silicon_corpus/README.md) has separate inputs and tolerances.
