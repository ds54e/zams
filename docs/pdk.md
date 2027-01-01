# Open-PDK models and qualification

## Built-in BSIM4

A fresh installation can run qualified level 54 and 14 NMOS and PMOS cards with the built-in quasi-static BSIM4.8.3 engine. No OSDI installation is needed for this inverter. The same model works with `zams op`, `zams dc`, `zams ac`, electrical rule checks and the [convergence doctor](checks.md#diagnose-convergence-and-check-electrical-rules).

```sh
cat > inverter.sp <<'SPICE'
* BSIM4 inverter
.model mn nmos level=54 vth0=.5 k1=.53 k2=-.0186
.model mp pmos level=54 vth0=-.5 k1=.53 k2=-.0186
Vdd dd 0 1.8
Vin in 0 PWL(0 0 10p 0 50p 1.8 150p 1.8 190p 0)
Mp out in dd dd mp l=160n w=1.1u
Mn out in 0 0 mn l=160n w=1.1u
Cout out 0 4f
.tran 10p 2n
.meas tran bottom min v(out)
.meas tran peak max v(out)
.end
SPICE
zams sim inverter.sp --probe 'v(out)' --json
zams check --erc inverter.sp --json
zams why convergence inverter.sp --json
```

The output swings below 0.1 V and above 1.7 V. All eight ERC checks pass. To try level 14, change both `level=54` entries to `level=14`.

Zams selects a BSIM4 bin by comparing `W/NF` with `wmin` and `wmax` by default.
ngspice 47 defaults to total `W`. Set `.option wnflag=0` for total width or
`.option wnflag=1` for per-finger width. An instance setting overrides the
option. If the defaults select different cards, `sim --verify-ngspice`
stops and identifies the two selections. Naming a card directly bypasses bin selection.

A loaded BSIM4 descriptor takes precedence. The built-in engine rejects unsupported model and instance parameters. Use `bsim4_ecl.osdi` for BSIM4 device noise or parameter sensitivities. Named PDKs still need their model cards and required engines. `zams pdk doctor` checks those installations separately.

The built-in engine checks effective parameters for each instance after
length and width binning. For example, `pclm` must be positive and `dvt1`
must be nonnegative. The reference oxide thickness `toxref` must be positive,
and `lintnoi` must not exceed half the effective channel length.
Setting `paramchk=0` leaves fatal checks active.

The SKY130 `nfet_g5v0d10v5` and `pfet_g5v0d10v5` TT cards use
`igcmod=0` and `igbmod=0`. The built-in engine accepts the cards' inactive
gate tunneling coefficients and uses the electrical and physical oxide
thicknesses in setup. Active channel or body tunneling (`igcmod=1`,
`igcmod=2` or `igbmod=1`) requires `bsim4_ecl.osdi`. With `diomod=1`,
`bvs`, `xjbvs` and `ijthsrev` have no effect. With `capmod=2` the evaluator
derives the flat-band voltage independently of `vfbcv`.

## Passive RC export

Use `zams pdk rc --subckt-out` to turn a flat RC SPICE deck, DSPF or SPEF into a passive reduced-order model. List 1 to 64 distinct signal ports in pin order. Each internal node needs a DC path to a port or ground. Ports may be open at DC.

```sh
cat > bus.sp <<'SPICE'
* RC interconnect
R1 near mid 50
C1 mid 0 100f
R2 mid far 50
.end
SPICE
zams pdk rc --netlist bus.sp --ports near,far --fmax 20G \
  --subckt-out bus.subckt --touchstone-out bus.s2p --json
```

Include `bus.subckt` and instantiate `Xbus near far rc_rom`. The same order applies to the two-port Touchstone file. Check `summary.relative_bound` against `summary.rtol` (default `1e-4`) for the relative admittance error from DC through 20 GHz. The certificate reports passivity, reciprocity, realized state count and file digests. The S-parameter check samples DC and 100 logarithmically spaced frequencies. `--order` limits Krylov blocks, with up to one state per port per block. Use `--reduce` separately to write a reduced DSPF.

## Do this first

For prebuilt models, start with [installed models](#installed-models). The
following tools are for maintainers building the libraries.

1. Build locally on Linux x86_64. Archive signing still uses test keys.
2. Install Bash, curl, tar, Git, SHA-256 tools, the OpenVAF LLVM runtime, a C toolchain with an ELF linker, make, readline development headers and Python 3.9+.
3. Build from source in a writable directory. Setup verifies [pinned inputs](../scripts/osdi-inputs.sha256). Run `./scripts/setup_osdi_toolchain.sh --check-only` to check files and hashes without downloading.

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

Install a trusted engine archive first. Then run
`zams pdk install sky130 --from-archive zams-pdk-sky130.tar.gz`.
The three portable kits use [embedded SHA-256 pins](../crates/zams-cli/pdk/archives.lock).
Supply `--sha256 HEX` for another trusted build. Reinstall a pinned kit
with `zams pdk install sky130 --offline`. Extraction needs tar and gzip.
Installation and doctor require no Python, compiler or OpenVAF.
With the pinned tarball beside the executable, `zams pdk install sky130`
finds it by name. For a server, use `zams pdk install sky130 --url "$url"`.

The `zams.osdi-bundle/2` host manifest lists `engines` by filename stem.
Every engine entry includes `osdi_minor` (integer), `noise_typed` (boolean)
and `noise_laws` (array of strings). The list must match the engines present.
A BSIM4-only target supports SKY130 and GF180MCU. SG13G2 and SG13CMOS5L
need `psp103`. SG13G2 can also use `vbic_1p3` for HBTs. A missing required
engine gives `MODEL_UNAVAILABLE` and exit 3, even if an old engine remains cached.

Portable archives use the same schema with `target` set to `any`, a
`kit`, an `index`, the required `engines` and per-file `entries` containing
`path`, `sha256` and optional `size_bytes`. These install cards without
probing native code or changing the active engine generation.
Maintainers can run `python3.12 crates/zams-cli/pdk/stage.py --pack sky130 ROOT zams-pdk-sky130.tar.gz --bipolar-overlay`
on a broad tree. The overlay supplies missing four-terminal bipolar models,
the HVT varactor and the corrected ESD include. It uses typical bipolar
parameters for mixed MOS corners. Omit the overlay on a complete index.
For GF180MCU, pass the directory containing `sm141064.ngspice` to
`stage.py --pack gf180mcu ROOT zams-pdk-gf180mcu.tar.gz`. For SG13G2,
use `stage.py --pack sg13g2 ROOT zams-pdk-sg13g2.tar.gz` with the directory
containing `cornerMOSlv.lib`. Compare the printed hashes with the lock file.

| Input | Command | Dependencies and effect |
| --- | --- | --- |
| Trusted local archive | `zams pdk install --from-archive "$archive" --sha256 "$digest"` | Python-free. Verify archive bytes with Rust SHA-256 and extract with system tar |
| Trusted remote archive | `zams pdk install --url "$url" --sha256 "$digest"` | Python-free. Also needs curl. Supply the digest independently |
| Named kit | `zams pdk install sg13g2 --from "$ZAMS_OSDI_DIR"` | Offline Rust staging of prebuilt models. Also supports sky130, gf180mcu, bsim4-ecl, vbic and asap7 |
| Pinned checkout | `zams pdk install sg13cmos5l --from /path/to/IHP-Open-PDK` | Verify every card and the license. Install the engines separately. TR-1um also supports this workflow |
| Diagnose | `zams pdk doctor --json` | Inspect `tools` and `pdks` separately for missing engines, cards or digest failures |

Each run selects one generation under
`$XDG_DATA_HOME/zams/osdi` (normally `~/.local/share/zams/osdi`).
Install, doctor and rollback accept `--dest DIR`. For a custom root, pass
`--dest DIR` to both archive installs. Cards go under `DIR/pdk`. Set
`ZAMS_OSDI_DIR` to the absolute root for simulation. The `current` and
`previous` pointers are regular SHA-256 files. Reinstall to repair them.

Archive targets are `linux-x86_64`, `linux-aarch64`, `windows-x86_64` and
`aarch64-apple-darwin`. [Signed releases](verification.md#verify-the-result)
require `gpgv`, the original filename, `--sums SHA256SUMS --sig SHA256SUMS.asc`
and approved per-file licenses. `--offline` reverifies cached signatures.
Verify `--sha256` independently. Digest installs and doctor accept
[v1 archives](contract.md) with optional VBIC and no `license` fields.
After digest, path and host checks, a child probes ABI and descriptor
(five seconds per engine, no sandbox).

Install caches verified archives under `$XDG_CACHE_HOME/zams/osdi/archives/<sha256>`
or `DIR/archives` with `--cache-dir DIR`. Offline installs recheck cached bytes
without curl. Keep the signed files for recovery.

```sh
zams pdk install --offline --sha256 "$digest"
zams pdk doctor --json
zams pdk rollback
```

A generation switch saves the old verified digest in `previous` and
atomically replaces `current`. Reinstalling the active digest preserves
rollback. Rollback rechecks the previous generation locally. A damaged
current generation cannot become a rollback point. Repair by reinstalling
the same trusted archive. During repair the CLI moves damaged files to
`.zams-quarantine-*/<sha256>`, removes them after publication or attempts
restoration and reports any recovery path on failure.

Doctor defaults to text. JSON reports `ok`, `models` with hashes and ABIs,
`tools` and `pdks`. Missing optional tools or cards leave archives valid.
Pointer, integrity or native load failures return nonzero with recovery
instructions. Explicit `--dest` requires an active archive. For legacy
discovery inspect `ok` even on exit 0. Default-root pointers without an
installer lock allow trailing whitespace. Doctor reports broken legacy
pointers in `current.error` and skips loading. Managed pointers require
exactly 64 hex digits.

Archive engines and foundry model cards are separate. Packaged BSIM4 must export `ZAMS_OSDI_EVAL_BATCH_V1`. The Berkeley adapter batches BSIM4 evaluations by default.

### Local bundles

Named installation without `--from` looks for `$ZAMS_OSDI_DIR`, then `third_party/osdi` beside the executable or at the checkout root for a local Cargo build. Supply a full bundle for cards. Named objects live under `$ZAMS_CACHE_DIR/pdk` or `$XDG_CACHE_HOME/zams/osdi/pdk`, normally `~/.cache/zams/osdi/pdk`. Use absolute paths for `ZAMS_OSDI_DIR`, `ZAMS_CACHE_DIR`, `ZAMS_SKY130_MODELS` and `ZAMS_OPENVAF_BIN`. Remove a stale override when selecting an installed archive.

### IHP SG13CMOS5L

Install a trusted `psp103.osdi` engine first. SG13CMOS5L can reuse the
engine installed for SG13G2. Zams takes only data from the pinned
checkout. The two kits keep separate model cards and
receipts. Doctor reports `sg13cmos5l` as installed when its engine and cards
are ready. Its provenance is `shuttle-unverified`.

Run `zams pdk install sg13cmos5l` to fetch the
[pinned IHP-Open-PDK snapshot](https://github.com/IHP-GmbH/IHP-Open-PDK/tree/e73adb4045731ddec21634146d536380057f6a26/ihp-sg13cmos5l/libs.tech/ngspice/models)
with curl. For offline installation, use
`zams pdk install sg13cmos5l --from /path/to/IHP-Open-PDK`.
Zams selects `ihp-sg13cmos5l/libs.tech/ngspice/models` and verifies the
repository's Apache-2.0 `LICENSE` and all 33 model files. It resolves the
25 pinned links to shared SG13G2 cards and checks the target bytes before
storing regular files. For a standalone `ihp-sg13cmos5l` tree, supply
the resolved files and keep `LICENSE` at the tree root. You can also
point `--from` directly at a flat `models/` directory with `LICENSE`
inside it or in its parent.

Use `.lib sg13cmos5l mos_tt` for the typical low-voltage MOS section of
`cornerMOSlv.lib`. The shorthand `.include sg13cmos5l` selects that same
section. For another corner, use its section name, such as
`.lib sg13cmos5l mos_ff`. The alias `ihp-sg13cmos5l` works for both
installation and deck selection. The bare `.lib cornerMOSlv.lib mos_tt`
lookup still selects SG13G2 when no local file exists.

### OpenSUSI TR-1um

The [TR-1um snapshot](https://github.com/OpenSUSI/TR-1um/tree/79d27a16af76cb7105583babac93e848db430d0b)
uses the IP62 model set. Zams labels it `shuttle-unverified`. The snapshot
has no measured silicon correlation data. PMOS, NMOS and MNE use BSIM3
3.3 (`bsim3v3.osdi`). MPE uses 3.2
(`bsim3v32.osdi`). Doctor checks both, and simulation loads the revisions
used by the instantiated devices.

Install a trusted host archive with both engines or point the OSDI
directory above at both files and their `.osdi.sha256` sidecars.
Run `zams pdk install tr1um` to fetch the pinned files with curl, or
`zams pdk install tr1um --from /path/to/TR-1um` for an offline checkout.
The [compiled registry](../crates/zams-cli/src/pdk_install/kits.rs) fixes
the revision and SHA-256 of every file, including the Apache-2.0 LICENSE
and ngspice startup file. The checkout supplies data only. The installer
ignores local manifests and never executes the startup file. Use
`.include tr1um` in the deck, then instantiate a device such as
`Xn out in 0 0 NMOS w=10u l=2u`. Zams accepts the mismatched closing
name on the upstream PMOS subcircuit. As in ngspice-47, Zams reports
and ignores the unsupported diode limits `imax` and `imelt`. The IP62
`DNO` placeholder has only commented-out parameters. Zams warns and
uses the default D model for this empty `Diode \` continuation.

To run a trusted external builder explicitly, use
`zams pdk build bsim3 --builder /path/to/build.sh -- ARGS`.
Replace `ARGS` with the builder's own arguments or omit `-- ARGS`.
Without `--builder`, run from a trusted checkout containing
`tools/osdi-bsim3/build.sh`. Set `WORK` to a private directory outside the
checkout for this [pinned Linux x86-64 recipe](../tools/osdi-bsim3/README.md).
The builder writes the libraries, checksum sidecars and Berkeley notices
under `$WORK/osdi`. Cargo and kit installation never invoke it.

### Local layout profiles

Point `DIR` at the variant or its parent. If Zams finds both SKY130A and
SKY130B trees or index files, specify `zams pdk install sky130A --from DIR`
or `zams pdk install sky130B --from DIR`. Both use the `sky130` receipt.
For example, `.lib sky130B tt` and `.lib sky130 tt` select the same
installed model tree. Installing another profile replaces that selection.
For open_pdks, include the whole variant so relative paths between
`libs.tech` and `libs.ref` work. For SKY130 cards that use BSIM3 3.2,
supply `bsim3v32.osdi` through a host archive or `--osdi`. Installing
SKY130 from a directory skips this optional engine. The
[SKY130 special-cell check](../tools/osdi-bsim3/README.md#sky130-special-cells)
covers level 49 with `version=3.2`. When normal bin selection finds a gap,
Zams accepts a unique BSIM3 bin less than 1 nm away on each out-of-range
axis, matching ngspice-47 at the outer edges of these cells.

`gf180mcuD`, `GF180MCU-D` and `WaferSpace` select `gf180mcu`. A WaferSpace
request prefers `WaferSpace/gf180mcuD` over a sibling `gf180mcuD`.
It also accepts a standalone `gf180mcuD` tree. A `gf180mcuD` request
rejects WaferSpace trees and indices. Within a tree, an exact profile
index takes priority over a generic index, then a compatible one.
Archives supply generic cards. Use `--from DIR` to select a profile.
For an IHP checkout, `sg13g2` also searches
`ihp-sg13g2/libs.tech/ngspice/models`.

The installer prints the selected index path to stderr. Local SKY130,
GF180MCU and SG13G2 cards have no pinned upstream digest. Zams checks
the `LICENSE` in the model directory, a named variant or the IHP checkout
root against the registry and accepts trees without one.

### Offline checksum sidecars

- For a prebuilt library in `osdi/` or at bundle root, supply a root `pdk_manifest.json` with exactly one matching `osdi_libraries` entry (`file` basename and `sha256`), or an adjacent `<model>.osdi.sha256` containing just 64 hexadecimal digits. If both exist, both must match.
- Use the maintainer toolchain to rebuild stale engines before distribution. The installer only consumes prebuilt engines.

## Bind cards and engines

On a SPICE `.model` card, `level` and the literal `version` select the model
before Zams binds other fields. Strings and version numbers retain their
spelling, including trailing zeros. Zams warns about unknown passive
parameters and keeps them as opaque text. It resolves OSDI inputs against
the loaded descriptor in the declaration scope. Strict native device
models reject unsupported keys.

| Kit | Deck selection | Engine and scope |
| --- | --- | --- |
| [ASAP7](../crates/zams-cli/pdk/ASAP7.md) | `.lib asap7 tt` | BSIM-CMG, predictive, not silicon-correlated |
| SKY130 | `.lib sky130 tt` | `bsim4_ecl.osdi` for 1.8 V, LVT, HVT and 5 V MOS. The broad tree also includes bipolar, poly resistor and MIM cards. Use `.options scale=1u` for dimensions given in micrometres |
| GF180MCU | `.lib gf180mcu typical` | `bsim4_ecl.osdi` for binned 3.3 V MOS |
| IHP SG13G2 | `.lib sg13g2 mos_tt` | `psp103.osdi`, PSP103VA. Check channel `ids` versus terminal `ide` |
| IHP SG13CMOS5L | `.lib sg13cmos5l mos_tt` or `.include sg13cmos5l` | `psp103.osdi` for low-voltage MOS, shuttle-unverified |
| OpenSUSI TR-1um | `.include tr1um` | BSIM3 3.3 and 3.2, shuttle-unverified |
| ISHI-kai OpenRule1um | External NMOS/PMOS cards with `LEVEL=8` | Supply `bsim3v3.osdi` separately. [Illustrative inverter](../examples/xschem/openrule1um_bsim3v3_inv.spice) |

For a mixed SG13G2 deck, load the providers in one command, for example
`zams op bias.sp --osdi psp103.osdi,r3_cmc.osdi --osdi mosvar.osdi,vbic_1p3.osdi --op-info`.
The corresponding descriptors are `PSP103VA`, `r3_cmc`, `mosvar` and
`vbic13_4t`. A `.model` using `psp103` can select a loaded `PSP103VA`
when no exact module exists. Thermal and NQS variants remain separate.
The generic `vbic` spelling prefers an exact module, then `vbic13_4t`,
then `vbic13_5t`.

The [mixed SG13G2 operating-point test](../crates/zams-cli/tests/v012_gui_op_dc_raw.rs)
uses `cornerMOSlv.lib mos_tt`, `cornerMOShv.lib mos_tt`, `cornerRES.lib res_typ`
and `cornerHBT.lib hbt_typ`. It compares repeated options with a reversed
comma-separated list. It skips if the four libraries under `$ZAMS_OSDI_DIR/osdi`
or the corner files under `$ZAMS_OSDI_DIR/pdk_models/ihp-sg13g2-models/models`
are missing. The tested OSDI 0.4 `vbic13_4t` descriptor does not expose
`vbe_max`, `vbc_max` or `vce_max`. Zams warns and retains these as text.
A successful bias solve does not establish compliance with those limits.

Zams processes repeated and comma-separated `--osdi` arguments in order,
before libraries named in the deck. Repeating the same canonical path is
harmless. Distinct libraries that export the same descriptor name, ignoring
ASCII case, produce a diagnostic naming both paths. A single library must
also have unique descriptor names.

For the GF180MCU typical corner, set `.param fnoicor=0` before the
`.lib` line unless your design settings already provide that noise selector.
SKY130 sheet resistors apply the width correction at both edges by default.

The SKY130 `res_high_po_0p35` model has a known small-signal difference.
At 27 °C in TT with `l=2` and 1 V bias, Zams gives 363.32 µS at 1 kHz,
matching ngspice-47’s DC slope. Its AC result is 370.52 µS because
ngspice-47 reverses the sign of `d/dx pow(x,3)` for `x<0`. It also
omits the poly thermal noise that Zams includes.

`$PDK_ROOT` points to the PDK installation and `$PDK` names the kit. For example, `.lib "$PDK_ROOT/$PDK/libs.tech/ngspice/sky130.lib.spice" tt` selects local cards. Local files take precedence over kit shortcuts. Explicit `--osdi FILE` or deck `pre_osdi` takes precedence over automatic engine selection. Use `zams pdk inspect --osdi FILE` to list native outputs and `zams op --netlist FILE --op-info` to check the actual binding. For Verilog-AMS see [connectrules](cosim.md#verilog-ams-connectrules-and-cycle-checks).

## Qualification

`zams pdk check-bin` compares the drain transconductance and selected charge
rows just below and above a length or width boundary. Supply terminal voltages
with `--bias d=1,g=0.8,s=0,b=0`. Omitted terminals default to zero. Zams
solves for unpinned internal electrical nodes and includes their response to
the gate voltage in the terminal transconductance. This can differ from the
intrinsic `gm` reported by `op --devices` when the model includes series
resistance. An explicit internal bias pins that node. Use `--drain di` to
probe an intrinsic drain named `di`.

The v0.12.0 three-PDK comparison passed **720/720** with zero skips against pinned ngspice-47 and 0 ULP between 1T and 4T. It measures simulator agreement. It provides no measured silicon or foundry sign-off.

- [450 primitive cases](../crates/zams-cli/tests/suite_l7_v012/v012_pdk_matrix.rs) cover ten benches per kit × five process corners × −40, 27 and 125 °C. Supplies are 1.8 V, 3.3 V and 1.2 V respectively for SKY130, GF180MCU and SG13G2. [270 design cases](../crates/zams-cli/tests/suite_l7_v012/v012_public_designs.rs) complete the comparison.
- For live primitive replay provide `ZAMS_TIER3_DIR` containing `pdks/`, a complete `ZAMS_OSDI_DIR` with native libraries and [matching inputs](../crates/zams-cli/tests/v012_pdk_matrix/goldens.json). Run `python3 scripts/pdk_diff.py --verify`. Running the script without arguments regenerates references.
- The [18-deck offline smoke pack](../tests/pdk_qual/tier_a_manifest.json) uses built-in devices only. Run the command below from the repository root. Expect 18 PASS cases, a 1 µV voltage bound and identical CSV hashes for both worker counts. Inspect [check status](cli.md#output-schemas-and-exits) for missing evidence.

```sh
zams check --manifest tests/pdk_qual/tier_a_manifest.json --thread-set 1,4 --json
```

### HiSIM_HV and MVSG qualification limits

The [tested OpenVAF builds](../crates/zams-cli/pdk/ASAP7.md#live-model-limits) have these limits.

- HiSIM_HV 2.51 (`hisimhv_va`, level 73) fails the low-bias gate-charge check at row 1, column 1. The stamp gives 9.10 fF versus 12.75 fF by finite difference.
- MVSG 3.2.0 (`mvsg_cmc`) leaves empty DC rows for `trapselect=1` (`dtrapin2`) and `trapselect=2` (`tr`). Both modes fail qualification. With trapping off, a 1 mK thermal step resolves the −40 °C current derivative.

### Real-circuit corpus

The [12 original circuit decks](../tests/real_circuits/README.md) cover the three kits, OpenRule1um and extracted RC examples. Run `cargo test --offline --locked -p zams-cli --test v014_real_corpus` for local MOS1 models. With `ZAMS_REQUIRE_PDK_BUNDLES=1` supply external models and ngspice-47 for live checks. The [historical corpus](../crates/zams-cli/tests/silicon_corpus/README.md) has separate inputs and tolerances.
