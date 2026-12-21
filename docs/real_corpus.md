# Real-Circuit Open-PDK Corpus I

Zams v0.14.0 adds 12 Apache-2.0 open-PDK benchmark circuits in
[`tests/real_circuits/`](../tests/real_circuits/README.md). Zams contributors
modeled these circuits on SKY130, GF180MCU, IHP SG13G2, ISHI-kai OpenRule1um
and Tiny Tapeout-style PEX. The decks contain no foundry files or third-party
tapeout netlists.

## Corpus overview

By default the benchmarks run offline with local MOS1 cards, junctions,
controlled sources and passives. The corpus test compares one- and four-thread
results at 0 ULP and checks the regression bounds in the
[manifest](../tests/real_circuits/manifest.json).

With `ZAMS_REQUIRE_PDK_BUNDLES=1`, the corpus test also requires external
PDK models and `ngspice-47` for live comparisons. Zams uses
`bsim4_ecl.osdi` for SKY130 and GF180MCU and `psp103.osdi` for IHP SG13G2.
OpenRule1um adds LEVEL=8 comparisons in Zams when `bsim3v3.osdi` is staged.
The Tiny Tapeout-style benches use local parasitic networks in both modes.

| Family | Circuits | Analyses & focus |
| --- | --- | --- |
| SKY130 | `sky130_bandgap`, `sky130_ldo`, `sky130_ota` | Bandgap temperature sweep (`-40..125 °C`), LDO regulation/load step, OTA DC/AC gain & phase margin |
| GF180MCU | `gf180_folded_ota`, `gf180_ring` | Folded-cascode OTA AC gain/phase margin, ring oscillator transient frequency |
| IHP SG13G2 | `sg13g2_gmid`, `sg13g2_vco` | `gm/Id` DC sweep, VCO transient oscillation |
| ISHI-kai OpenRule1um | `openrule1um_chain`, `openrule1um_timer` | Inverter delay chain and timer transient (`LEVEL=8` BSIM3v3 recognition and live `bsim3v3.osdi` parity when staged) |
| Tiny Tapeout-style PEX | `pex_chain`, `pex_dac`, `pex_hold` | Coupled RC-tree delay chain, DAC settling (`0.1%`), comparator hold kickback |

Run the offline and live verification suites from the repository root.

```sh
cargo test --offline --locked -p zams-cli --test v014_real_corpus
cargo test --offline --locked -p zams-cli --test v014_real_corpus_parity
ZAMS_REQUIRE_PDK_BUNDLES=1 cargo test --offline --locked -p zams-cli --test v014_real_corpus --test v014_real_corpus_osdi
```

## Zero-Python `zams pdk install` & portable OSDI archives

[`.github/workflows/osdi-archive.yml`](../.github/workflows/osdi-archive.yml)
takes staged, precompiled libraries for Linux x86-64 and AArch64, plus
`LICENSE` and `NOTICE`. It checks the source run before downloading artifacts,
verifies the ELF machine and scans disassembly for x86 VEX/EVEX prefixes or
Arm SVE registers as baseline-ISA checks.

The workflow runs [`scripts/build_osdi_archive.py`](../scripts/build_osdi_archive.py)
with `--verify-reproducible` to compare two builds of each archive. It checks
the SHA-256 receipt and uses `--check-bundle` to verify the manifest and
payload before uploading the artifacts for review.

`zams pdk install` uses the system `curl` for downloads and `tar` for extraction.
It verifies the trusted archive digest and each entry's SHA-256 in Rust.
Installation requires no Python runtime. The command prints the verified
bundle directory. Flat bundles expose the models there and under `osdi/`,
with `LICENSE` and `NOTICE` at the bundle root.

## SPICE3 `.raw` export across all analyses

Use `--raw-out FILE.raw` for binary SPICE3 output and add `--raw-ascii` for
text. The CLI tests exercise both formats for `op`, `dc`, `sim` (transient),
`ac`, `noise`, `stb`, `sp`, `hb` and non-cosim `mc`.
