# Local PDK setup

Use a trusted OSDI bundle. Installation loads native code to check its ABI and
descriptor. Python 3 stages the files locally. No command downloads models.

```sh
zams pdk doctor
zams pdk install sg13g2 --from "$ZAMS_OSDI_DIR"
zams pdk install sky130
zams pdk install bsim4-ecl
zams pdk doctor --format json
```

Without `--from`, the CLI uses `ZAMS_OSDI_DIR`, then looks for
`third_party/osdi` beside the executable (at the checkout root for a local
Cargo `target/` build). Supply the full bundle to include foundry cards.

For a prebuilt library under `osdi/` or directly in the bundle, supply either
a `pdk_manifest.json` at the bundle root with exactly one matching
`osdi_libraries` entry (`file` basename and `sha256`), or an adjacent
`<model>.osdi.sha256` containing just the 64 hexadecimal digits. If both
are present, both must match. Obtain the checksum from a trusted source.

When distributing a cached BSIM4 library, include its adjacent
`bsim4_ecl.osdi.sources.sha256`. This digest covers the adapter C file,
shim header, preparation script and upstream hash list. A mismatch triggers
an offline rebuild even if timestamps were preserved. For older bundles
without this file, installation checks the checkout timestamps and any
source digest previously cached for the same library bytes.

The SG13G2 source build checks OpenVAF-R, `psp103.va` and its includes
against the hashes embedded from `scripts/osdi-inputs.sha256` before
using the build cache or compiling.

| Kit | Native library | Offline build alternative |
| --- | --- | --- |
| sg13g2 | psp103.osdi | OpenVAF-R and the IHP PSP103 Verilog-A sources |
| sky130, bsim4-ecl | bsim4_ecl.osdi | Python 3.9+, C99 compiler, ELF linker, pinned osdi.h and tarballs/ngspice-47.tar.gz |

Use `.lib sg13g2 mos_tt` or `.lib sky130 tt` in a deck with the corresponding
cards installed. The SKY130 index covers the bundle's nfet_01v8 and pfet_01v8
families. For dimensions in micrometres, use `.options scale=1u` with SKY130.
Local files take precedence. Ordinary file-based `.lib` cards also bind the
installed descriptor automatically. Explicit native library options override
automatic binding.

Installation prints the cached library path. Objects live under
`$ZAMS_CACHE_DIR/pdk` or `$XDG_CACHE_HOME/zams/osdi/pdk` (default
`~/.cache/zams/osdi/pdk`). Doctor checks installed SHA-256 digests without
writing the cache. Its JSON `tools` and `pdks` entries report individual
failures. Rerun the same install command to repair a damaged library.
