# Third-Party Notices

## Sources distributed with Zams

- `crates/zams-cli/tests/pdk/sky130.lib.spice` is an abbreviated SkyWater SKY130 model-library fixture. Copyright 2020 The SkyWater PDK Authors, Apache-2.0.
- `crates/zams-solve/tests/support/pnpmpa.lib` contains parameters from the IHP SG13G2 typical HBT corner. Copyright 2023 IHP PDK Authors, Apache-2.0.
- The deterministic math kernels are derived from rust-lang/libm. The original notices and applicable terms accompany the kernels in [LICENSE-libm.txt](crates/zams-detmath/LICENSE-libm.txt).
- The mock OSDI fixtures use the OpenVAF 0.3 and 0.4 interface headers from SemiMod GmbH and OpenVAF contributors under [MPL-2.0](LICENSES/MPL-2.0.txt). The BSIM4 builder also uses the unmodified OpenVAF-Reloaded v24.0.2mob [`osdi_0_4.h`](crates/zams-osdi/tests/osdi_mock/osdi_0_4.h) as its ABI header, staged as `osdi.h` (SHA-256 `0f3eeb9ef3c9f0bea9b3c59f34c632555e2367f6e28722e219d8c3f1d655a16f`).
- The [CLI PDK helpers](crates/zams-cli/pdk/) use Apache-2.0. The [Berkeley BSIM4 adapter and builder](crates/zams-osdi/pdk/) use Apache-2.0 OR MIT. The checksum list identifies the upstream ECL-2.0 files.
- [`crates/zams-solve/src/osdi/bsim4_soa.rs`](crates/zams-solve/src/osdi/bsim4_soa.rs) adapts UC Berkeley BSIM4 4.8.3 from the pinned ngspice-47 copies of `b4temp.c` and `b4ld.c` for batched evaluation and bias derivatives in Rust. Copyright 2025 University of California, 1985 - 2018 Regents of the University of California and others, and Zams contributors. License `Apache-2.0 AND ECL-2.0 AND BSD-3-Clause`.

### GTKWave FST test reader

The Unix CLI tests compile [GTKWave FST sources](crates/zams-cli/tests/support/gtkwave/)
from [Verilator v5.020, `include/gtkwave`](https://github.com/verilator/verilator/tree/5c5314b39cd888f427807d626e1502cbf222c292/include/gtkwave).
These files are used only in test executables. The snapshot includes
`fst_config.h` and the following sources and headers. Only whitespace
in `fstapi.c` and `lz4.c` was normalized.

**GTKWave `fstapi.c` and `fstapi.h` (MIT)**

```text
Copyright (c) 2009-2018 Tony Bybell.
Copyright (c) 2009-2023 Tony Bybell.

Permission is hereby granted, free of charge, to any person obtaining a
copy of this software and associated documentation files (the "Software"),
to deal in the Software without restriction, including without limitation
the rights to use, copy, modify, merge, publish, distribute, sublicense,
and/or sell copies of the Software, and to permit persons to whom the
Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL
THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
DEALINGS IN THE SOFTWARE.
```

**FastLZ 0.1.0 `fastlz.c` and `fastlz.h` (MIT)**

```text
FastLZ - lightning-fast lossless compression library

Copyright (C) 2007 Ariya Hidayat (ariya@kde.org)
Copyright (C) 2006 Ariya Hidayat (ariya@kde.org)
Copyright (C) 2005 Ariya Hidayat (ariya@kde.org)

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
```

**LZ4 1.7.1 `lz4.c` and `lz4.h` (BSD-2-Clause)**

```text
LZ4 - Fast LZ compression algorithm
Copyright (C) 2011-2015, Yann Collet.

BSD 2-Clause License (http://www.opensource.org/licenses/bsd-license.php)

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are
met:

    * Redistributions of source code must retain the above copyright
notice, this list of conditions and the following disclaimer.
    * Redistributions in binary form must reproduce the above
copyright notice, this list of conditions and the following disclaimer
in the documentation and/or other materials provided with the
distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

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
- **ngspice OSDI interface (`ngspice47_osdi.h`)**
  - The reference simulator has a separate **MPL-2.0** header (© 2022 SemiMod GmbH). The Zams BSIM4 adapter uses the OpenVAF header identified above.
- **IHP Open-PDK `SG13G2` (`e73adb4045731ddec21634146d536380057f6a26`)**
  - Upstream: `https://github.com/IHP-GmbH/IHP-Open-PDK`
  - License: **Apache-2.0** (PDK model cards and infrastructure).
- **PSP 103.8.2 Compact MOSFET Model (`psp103.va` / `psp103_nqs.va`)**
  - Origin: **Si2 Compact Model Coalition (CMC)** / CEA-Leti / NXP Semiconductors / Delft University of Technology (bundled inside IHP Open-PDK `SG13G2`).
  - License: **Si2 CMC In-Code Statement** (not an OSI-approved license; prohibits charging a fee for the model code itself, requires attribution in product documentation, and requires retaining the CMC notice when redistributing compiled binaries). Because this repository does not commit `.osdi` binaries or `psp103.va`, users who fetch and compile `PSP103` via `scripts/setup_osdi_toolchain.sh` are subject to the Si2 CMC terms in `ihp_sg13g2/psp103/releasenotesPSP103.8.2.txt`.
- **Icarus Verilog (`iverilog` / `vvp` 12.0, `KT-5b` VPI oracle)**
  - Upstream: `https://steveicarus.github.io/iverilog/`
  - License: **GPL-2.0-or-later** (invoked as an external system binary for independent IEEE 1800 VPI verification).

### UC Berkeley BSIM Research Group, Berkeley BSIM4 4.8.3

Zams ships the native Rust BSIM4 kernel in source and binary distributions under `Apache-2.0 AND ECL-2.0 AND BSD-3-Clause`. These terms cover the Rust adaptation, Berkeley model equations and ngspice modifications, respectively. Zams never ships prebuilt `.osdi` libraries in its CLI or companion runner release tarballs or ZIP archives.

The optional [OSDI builder](crates/zams-osdi/pdk/prepare_bsim4_ecl.py) reads an external `ngspice-47.tar.gz`. The [source manifest](crates/zams-osdi/pdk/bsim4_ecl.sha256) pins 17 C files and two headers in `ngspice-47/src/spicelib/devices/bsim4/`. Each carries the UC Berkeley BSIM Research Group's BSIM4 4.8.3 **ECL-2.0** notice. The ngspice team's source modifications to integrate the model with ngspice are covered by **BSD-3-Clause** (Modified BSD, `ngspice-47/COPYING`). Copyright 1985 - 2018, Regents of the University of California and others. The [BSD notice, conditions and disclaimer](LICENSES/BSD-3-Clause.txt) accompany Zams.

Zams contributors adapted simulator integration, parameter checks and noise handling for OSDI. The builder removes the `ngspice/` includes, generates headers from the pinned inputs and compiles the model through the `Apache-2.0 OR MIT` Zams adapter. Run `python3 crates/zams-osdi/pdk/prepare_bsim4_ecl.py --provenance-check BUNDLE` to audit the compiler dependencies offline without building a shared library.

The complete [Educational Community License, Version 2.0 (ECL-2.0)](LICENSES/ECL-2.0.txt) accompanies this distribution. The upstream model notice follows.

> BSIM4 4.8.3 released on 05/19/2025
>
> BSIM4 Model Equations
>
> Copyright (c) 2025 University of California
>
> Project Directors: Prof. Sayeef Salahuddin and Prof. Chenming Hu
>
> Developers list: https://www.bsim.berkeley.edu/models/bsim4/auth_bsim4/
>
> Licensed under Educational Community License, Version 2.0 (the "License"); you may
> not use this file except in compliance with the License. You may obtain a copy of the license at
> http://opensource.org/licenses/ECL-2.0
> Unless required by applicable law or agreed to in writing, software distributed under the License is distributed on an "AS IS" BASIS, WITHOUT
> WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied. See the License for the specific language governing permissions and limitations
> under the License.
>
> BSIM4 model is supported by the members of Silicon Integration Initiative's Compact Model Coalition. A link to the most recent version of this
> standard can be found at: http://www.si2.org/cmc

## 3. Rust Crate Dependencies

The root `Cargo.lock` pins three external crates.

- **`libloading` (`0.8.9`)** — ISC License (used exclusively by `crates/zams-osdi` to load `.osdi` shared libraries).
- **`cfg-if` (`1.0.5`)** — MIT OR Apache-2.0 (Unix dependency of `libloading`).
- **`windows-link` (`0.2.1`)** — MIT OR Apache-2.0 (Windows dependency of `libloading`).

### Optional co-simulation runners

The separately built runners fetch their dependencies from crates.io. Their source
and binaries are separate from the prebuilt Zams CLI.

- [Veryl](https://github.com/veryl-lang/veryl) 0.23.0 (analyzer, metadata, parser and path) and [Celox](https://github.com/celox-sim/celox) `=0.19.0` (host runtime and SystemVerilog syntax) use MIT OR Apache-2.0. The standalone Celox companion uses Rust 1.100.1. The Zams workspace uses Rust 1.100.0.
- [BLAKE3](https://github.com/BLAKE3-team/BLAKE3) 1.8.9, used for Celox design identity, uses CC0-1.0 OR Apache-2.0 OR Apache-2.0 WITH LLVM-exception.

### libloading ISC License

```text
Copyright © 2015, Simonas Kazlauskas

Permission to use, copy, modify, and/or distribute this software for any purpose with or without
fee is hereby granted, provided that the above copyright notice and this permission notice appear
in all copies.

THE SOFTWARE IS PROVIDED "AS IS" AND THE AUTHOR DISCLAIMS ALL WARRANTIES WITH REGARD TO THIS
SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS. IN NO EVENT SHALL THE
AUTHOR BE LIABLE FOR ANY SPECIAL, DIRECT, INDIRECT, OR CONSEQUENTIAL DAMAGES OR ANY DAMAGES
WHATSOEVER RESULTING FROM LOSS OF USE, DATA OR PROFITS, WHETHER IN AN ACTION OF CONTRACT,
NEGLIGENCE OR OTHER TORTIOUS ACTION, ARISING OUT OF OR IN CONNECTION WITH THE USE OR PERFORMANCE OF
THIS SOFTWARE.
```
