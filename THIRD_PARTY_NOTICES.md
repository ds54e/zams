# Third-Party Notices

## Sources distributed with zams

- `crates/zams-cli/tests/pdk/sky130.lib.spice` is an abbreviated SkyWater SKY130 model-library fixture. Copyright 2020 The SkyWater PDK Authors, Apache-2.0.
- `crates/zams-solve/tests/support/pnpmpa.lib` contains parameters from the IHP SG13G2 typical HBT corner. Copyright 2023 IHP PDK Authors, Apache-2.0.
- The deterministic math kernels are derived from rust-lang/libm. The original notices and applicable terms accompany the kernels in [LICENSE-libm.txt](crates/zams-detmath/LICENSE-libm.txt).
- The mock OSDI fixtures use the OpenVAF 0.3 interface header and the OpenVAF-Reloaded v24.0.2mob `osdi_0_4.h` for ABI checks. The MPL-2.0 interface headers are in [osdi_mock](crates/zams-osdi/tests/osdi_mock/).
- The four zams PDK preparation and verification helpers in [pdk](crates/zams-cli/pdk/) are Apache-2.0. The Sky130 preparation tool adapts the BSIM4 model from an externally installed VA-Models checkout. The model retains its upstream terms, including CC BY-NC 4.0 for the pinned BSIM4 Verilog-A source.

---

## 1. Upstream Rust Simulators
- **`xezim` & `xezim-core`** (`aionhw/xezim`, `aionhw/xezim-core`)
  - License: `MIT OR Apache-2.0` (repository root `LICENSE`: Apache-2.0).

## 2. External Verification Toolchain & PDK (Fetched Locally, Not Committed)
- **OpenVAF-Reloaded (`openvaf-r` `v24.0.2mob`)**
  - Upstream: `https://github.com/OpenVAF/OpenVAF-Reloaded`
  - License: **GPL-3.0-only** (applies to the compiler binary; compiled `.osdi` outputs inherit the license of the input Verilog-A compact model).
- **`ngspice` (`ngspice-47`, reference SPICE oracle)**
  - Upstream: `https://ngspice.sourceforge.io/`
  - License: **Modified BSD (3-Clause BSD)** with components under **LGPL-2.1+**, **GPL-2.0+**, and **MPL-2.0** (`src/osdi/`).
- **OSDI C Interface Headers (`osdi.h` / `ngspice47_osdi.h`)**
  - Upstream: SemiMod GmbH / OpenVAF / ngspice OSDI interface.
  - License: **MPL-2.0** (`ngspice47_osdi.h`, © 2022 SemiMod GmbH).
- **IHP Open-PDK `SG13G2` (`e73adb4045731ddec21634146d536380057f6a26`)**
  - Upstream: `https://github.com/IHP-GmbH/IHP-Open-PDK`
  - License: **Apache-2.0** (PDK model cards and infrastructure).
- **PSP 103.8.2 Compact MOSFET Model (`psp103.va` / `psp103_nqs.va`)**
  - Origin: **Si2 Compact Model Coalition (CMC)** / CEA-Leti / NXP Semiconductors / Delft University of Technology (bundled inside IHP Open-PDK `SG13G2`).
  - License: **Si2 CMC In-Code Statement** (not an OSI-approved license; prohibits charging a fee for the model code itself, requires attribution in product documentation, and requires retaining the CMC notice when redistributing compiled binaries). Because this repository does not commit `.osdi` binaries or `psp103.va`, users who fetch and compile `PSP103` via `scripts/setup_osdi_toolchain.sh` are subject to the Si2 CMC terms in `ihp_sg13g2/psp103/releasenotesPSP103.8.2.txt`.
- **Icarus Verilog (`iverilog` / `vvp` 12.0, `KT-5b` VPI oracle)**
  - Upstream: `https://steveicarus.github.io/iverilog/`
  - License: **GPL-2.0-or-later** (invoked as an external system binary for independent IEEE 1800 VPI verification).

## 3. Rust Crate Dependencies
- **`libloading` (`0.8.9`)** — ISC License (used exclusively by `crates/zams-osdi` to load `.osdi` shared libraries).
- **`zams-api`**, **`zams-solve`** — zero external runtime crates beyond the Rust standard library and workspace crates.
