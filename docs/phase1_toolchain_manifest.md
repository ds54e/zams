# Host toolchain, PDK and OSDI ABI manifest

> **Historical note:** This manifest records the initial Phase 1 Zams verification toolchain snapshot. For current `v0.4.3` open-PDK qualification inputs, see [`docs/provenance.md`](provenance.md).

- **Host OS**: Ubuntu 24.04.5 LTS (`noble`, `x86_64`, WSL2 Linux, `libLLVM.so.18.1` system runtime)
- **Bundle Root**: `third_party/osdi/` (`156 MB` total, portable inputs pinned in `scripts/osdi-inputs.sha256`)
- **Shared Production ABI**: **OSDI `0.4`** (`OSDI_DESCRIPTOR_SIZE = 360`, backwards-compatible prefix `0..232` with OSDI `0.3` `sizeof = 240`)
- **Verified components** include `openvaf-r v24.0.2mob`, `ngspice-47` (`--enable-osdi --enable-klu --enable-xspice`), IHP Open-PDK `SG13G2` `PSP103` (`psp103.osdi` + `psp103_nqs.osdi`), C `sizeof`/`offsetof` probe and the flattened `mos_tt` model deck.

---

## 1. Pinned Toolchain & PDK Inventory

| Component | Version / Commit | Path (Pinned + System Symlink) | License | SHA-256 (Key Artifact) |
| :--- | :--- | :--- | :--- | :--- |
| **OpenVAF-Reloaded (`openvaf-r`)** | `v24.0.2mob` (`OpenVAF/OpenVAF-Reloaded`) | `third_party/osdi/bin/openvaf-r` & `/usr/local/bin/openvaf-r` | GPL-3.0-only (compiler binary; generated `.osdi` inherits VA model license) | Tarball: `b12b7b1726d103e1...3110`<br>Binary: `ca1037be094cbfec...ef3a` |
| **`ngspice` (Reference Oracle)** | **`ngspice-47`** (built from official SourceForge tarball with `--without-x --enable-osdi --enable-klu --enable-xspice --with-readline=yes --disable-debug --disable-openmp CFLAGS="-O2"`) | `third_party/osdi/local/bin/ngspice` (`bin/ngspice`, `/usr/local/bin/ngspice`) | Modified BSD (3-Clause BSD) + MPL-2.0 (`src/osdi/`) | Tarball: `894e649651f1838a...675f`<br>Binary: `0069c08054d4061a...0c8` |
| **IHP Open-PDK `SG13G2` (`PSP103` 103.8.2 + `moslv` models)** | `IHP-GmbH/IHP-Open-PDK` @ `e73adb4045731ddec21634146d536380057f6a26` (`2026-11-10`) | `third_party/osdi/ihp_sg13g2/{psp103,models}/` | Apache-2.0 (`ihp_sg13g2/LICENSE`; PSP103 VA under Si2/CEA-Leti/NXP BSD-like compact model license) | `psp103.osdi`: `8234100d42604e88...ad48`<br>`psp103_nqs.osdi`: `7a6bff2a6449f525...f25` |
| **OSDI C Headers** | `osdi.h` (`= osdi_0_4.h` from `OpenVAF-Reloaded v24.0.2mob`), `osdi_0_3.h` (`pascalkuthe/OpenVAF v23.5.0`), `ngspice47_osdi.h` | `third_party/osdi/{osdi.h,osdi_0_3.h,osdi_0_4.h,ngspice47_osdi.h}` | MPL-2.0 | `osdi.h` (`0.4`): `0f3eeb9ef3c9f0be...a16f`<br>`osdi_0_3.h`: `6838c643a3874612...599d` |

> **Why `ngspice-47` instead of Ubuntu Noble's apt `ngspice 42`?**
> `apt` ships `ngspice 42+ds-3build1`, which supports **OSDI `0.3` only** (`NGSPICE only supports OSDI v0.3 but ".../resistor.osdi" targets v0.4!`). Because `openvaf.semimod.de` is defunct and `OpenVAF-Reloaded v24.0.2mob` emits **OSDI `0.4`**, we built `ngspice-47` cleanly from source into `third_party/osdi/local/` and symlinked `/usr/local/bin/ngspice` (which supersedes `/usr/bin/ngspice` on `PATH`). `ngspice-47` natively loads **both** OSDI `0.3` (when `OSDI_DESCRIPTOR_SIZE` is absent) and OpenVAF-Reloaded OSDI `0.4+` (striding `OSDI_DESCRIPTORS` by `*OSDI_DESCRIPTOR_SIZE = 360`).

---

## 2. ABI verification and dynamic symbols

### Loader requirements
1. **Zero `DT_NEEDED` on `openvaf-r` `.osdi` binaries (`libm.so.6` requirement)**:
   `readelf -d psp103.osdi` has **0 `DT_NEEDED` entries** and leaves `exp`, `exp2`, `floor`, `log`, `pow`, `malloc`, `realloc`, `snprintf` undefined (`nm -D -u`). On Linux, `dlopen("psp103.osdi", RTLD_NOW)` fails with `undefined symbol: log` unless the host first opens `libm.so.6` with `RTLD_LAZY | RTLD_GLOBAL` (e.g., via `libloading::os::unix::Library::open(Some("libm.so.6"), RTLD_LAZY | RTLD_GLOBAL)`).
2. **OSDI `0.3` vs `0.4` Descriptor Stride**:
   - OSDI `0.3`: `OSDI_DESCRIPTOR_SIZE` symbol absent; `sizeof(OsdiDescriptor) = 240`.
   - OSDI `0.4`: `OSDI_DESCRIPTOR_SIZE` symbol exported (`= 360`); `sizeof(OsdiDescriptor) = 360`.
   - All offsets `0..232` (`name` through `load_jacobian_tran`) are **byte-identical** between `0.3` and `0.4` (`load_noise` drops its 5th `ln_noise_dens` pointer argument in `0.4`, keeping identical 8-byte function pointer size).
   - OSDI `0.4` appends `given_flag_model`, `given_flag_instance`, `num_resistive_jacobian_entries`, `num_reactive_jacobian_entries`, `write_jacobian_array_resist`, `write_jacobian_array_react`, `load_jacobian_with_offset_{resist,react}`, and nature/absdelay metadata (`240..359`).
   - Also note `LOG_LVL_MASK`: `7` in `osdi_0_4.h` vs `8` (historical typo) in `ngspice47_osdi.h`.
3. **Exported Symbols (`nm -D --defined-only psp103.osdi | grep -i osdi`)**:
   `OSDI_VERSION_MAJOR`, `OSDI_VERSION_MINOR`, `OSDI_NUM_DESCRIPTORS`, `OSDI_DESCRIPTOR_SIZE`, `OSDI_DESCRIPTORS`, `OSDI_NATURES`, `OSDI_NATURES_LEN`, `OSDI_DISCIPLINES`, `OSDI_DISCIPLINES_LEN`, `OSDI_ATTRIBUTES`, `OSDI_ATTRIBUTES_LEN`, `osdi_log`.
4. **Verilog-A Instance vs Model Parameter Attribute**:
   In `openvaf-r`, `parameter real r = 1e3;` defaults to a **model** parameter unless annotated `(* type="instance" *)`.

### Verified C `sizeof` / `alignof` / `offsetof` Table (`x86_64` SysV, `gcc`, `abi/osdi_abi_probe.c`)

| Struct | `sizeof` (0.3 / 0.4) | `alignof` | Key Field Offsets (Bytes) |
| :--- | :---: | :---: | :--- |
| `OsdiLimFunction` | `24` / `24` | `8` | `name=0, num_args=8, func_ptr=16` |
| `OsdiSimParas` | `32` / `32` | `8` | `names=0, vals=8, names_str=16, vals_str=24` |
| `OsdiSimInfo` | `72` / `72` | `8` | `paras=0(32), abstime=32(8), prev_solve=40(8), prev_state=48(8), next_state=56(8), flags=64(4)` |
| `OsdiInitErrorPayload` | `4` / `4` | `4` | `parameter_id=0` |
| `OsdiInitError` | `8` / `8` | `4` | `code=0, payload=4` |
| `OsdiInitInfo` | `16` / `16` | `8` | `flags=0(4), num_errors=4(4), errors=8(8)` |
| `OsdiNodePair` | `8` / `8` | `4` | `node_1=0, node_2=4` |
| `OsdiJacobianEntry` | `16` / `16` | `4` | `nodes=0(8), react_ptr_off=8(4), flags=12(4)` |
| `OsdiNode` | `48` / `48` | `8` | `name=0, units=8, residual_units=16, resist_residual_off=24, react_residual_off=28, resist_limit_rhs_off=32, react_limit_rhs_off=36, is_flow=40` |
| `OsdiParamOpvar` | `40` / `40` | `8` | `name=0, num_alias=8, description=16, units=24, flags=32, len=36` |
| `OsdiNoiseSource` | `16` / `16` | `8` | `name=0, nodes=8` |
| `OsdiDescriptor` | **`240` / `360`** | `8` | `name=0, num_nodes=8, num_terminals=12, nodes=16, num_jacobian_entries=24, jacobian_entries=32, num_collapsible=40, collapsible=48, collapsed_offset=56, noise_sources=64, num_noise_src=72, num_params=76, num_instance_params=80, num_opvars=84, param_opvar=88, node_mapping_offset=96, jacobian_ptr_resist_offset=100, num_states=104, state_idx_off=108, bound_step_offset=112, instance_size=116, model_size=120, access=128, setup_model=136, setup_instance=144, eval=152, load_noise=160, load_residual_resist=168, load_residual_react=176, load_limit_rhs_resist=184, load_limit_rhs_react=192, load_spice_rhs_dc=200, load_spice_rhs_tran=208, load_jacobian_resist=216, load_jacobian_react=224, load_jacobian_tran=232` <br>**0.4 ext**: `given_flag_model=240, given_flag_instance=248, num_resistive_jacobian_entries=256, num_reactive_jacobian_entries=260, write_jacobian_array_resist=264, write_jacobian_array_react=272, num_inputs=280, inputs=288, load_jacobian_with_offset_resist=296, load_jacobian_with_offset_react=304, unknown_nature=312, residual_nature=320, noise_source_type=328, load_noise_params=336, absdelay_count=344, absdelay_info=352` |

Full dumps are saved in `third_party/osdi/abi/layout_0_3.txt` and `layout_0_4.txt`.

### Live Compiled `.osdi` Descriptor Summary (`openvaf-r --target_cpu generic`)

| `.osdi` File | Model Name | Build Time | Nodes (`Term` + `Int`) | Collapsible | Jacobian (`Res` / `React`) | Params (`Inst`) | Opvars | `states` | `inst_size` / `model_size` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `osdi/resistor.osdi` | `va_res` | `0.02 s` | `2` (`2` + `0`) | `0` | `4` (`4` / `0`) | `2` (`1`) | `0` | `0` | `104 B` / `24 B` |
| `osdi/psp103.osdi` | `PSP103VA` | `2.32 s` | `13` (`4` + `9`: `NOI GP SI DI BP BI BS BD flow(NOII)`) | **`7`** | `56` (`53` / `33`) | `888` (`35`) | `236` | `0` | `7168 B` / `7160 B` |
| `osdi/psp103_nqs.osdi` | `PSPNQS103VA` | `5.66 s` | `49` (`4` + `45`) | **`7`** | `272` (`233` / `114`) | `891` (`35`) | `237` | `0` | `11720 B` / `7176 B` |

---

## 3. `ngspice-47` Smoke Tests & Flattened IHP `SG13G2` Deck Extraction

1. **Minimal Resistor OSDI 0.4 Smoke (`decks/res_smoke.sp`)**:
   - `N1 in out va_res_mod r=1k`, `C1 out 0 1p`, `V1 PULSE(0 1.0 0 100p 100p 1n 2n)`.
   - DC sweep `0 / 0.5 / 1.0 V` exact; transient `vout(1 ns) = 0.613125 V` (exact analytical `1 - exp(-0.95) ≈ 0.61325 V`).
2. **IHP SG13G2 `PSP103` CMOS Inverter (`decks/ihp_inv_smoke.sp`, `cornerMOSlv.lib mos_tt`)**:
   - `VDD = 1.2 V`, `sg13_lv_pmos (W=1.0µm, L=0.13µm)`, `sg13_lv_nmos (W=0.5µm, L=0.13µm)`, `Cload = 10 fF`, `Vin PULSE(0 1.2 100p 50p 50p 450p 1n)`.
   - **OP (`Vin=0 V`)**: `V(out) = 1.200001 V`, `I(Vdd) = -27.7957 pA`.
   - **DC Transfer (`0.0..1.2 V` step `0.2 V`)**: `1.200001`, `1.199994`, `1.198065`, `0.9641415`, `0.004264817`, `1.574568e-5`, `7.474668e-8 V`.
   - **Transient (`10 ps` step, `1.2 ns`)**: `v_low(400ps) = 2.93608 µV`, `v_high(900ps) = 1.19996 V`, `t_fall = 56.8654 ps`, `t_rise = 52.3807 ps`.
   - **`psp103_nqs.osdi` load check**: loads cleanly alongside `psp103.osdi` with zero warnings (`V(out) @ Vin=0.6V = 0.9640562 V`).
3. **Flattened Model Card Extraction (`decks/ihp_sg13g2_lv_flat.mod` + `decks/ihp_inv_flat.sp`)**:
   - **Extraction Catch**: Both `ngspice` `listing expand` (truncates `.model` lines at 4096 chars) and `showmod` (truncates parameter names > 11 chars and rounds to 6 digits) are lossy! Evaluating `cornerMOSlv.lib (mos_tt)` + `sg13g2_moslv_{stat,mod,parm}.lib` in full IEEE-754 `float64` precision (371 explicit parameters per model) produced `decks/ihp_sg13g2_lv_flat.mod` and `decks/ihp_inv_flat.sp` (zero `.lib`/`.param`/`.subckt`).
   - **Verification**: `ngspice -b decks/ihp_inv_flat.sp` runs with **ZERO warnings / ZERO errors** and matches `ihp_inv_smoke.sp` **bit-for-bit across every OP, DC sweep, and transient measurement** (`diff -u` empty: `BIT_EXACT_MATCH_ORIG_VS_FLAT`).
   - **Geometry dependence.** In `sg13g2_moslv_parm.lib`, a handful of `.model` parameters reference subcircuit geometry (`w`, `l`, `ng`, `m`, `pre_layout=1`), so flattened model cards are exact per `(W, L)` cell type (here nominal `NMOS 0.5µm/0.13µm` and `PMOS 1.0µm/0.13µm`).

---

## 4. Reproducing the checks

The ABI probe and smoke decks below require the archived bundle. For a new installation, follow the [base toolchain setup](provenance.md#base-toolchain).

```bash
# Verify the portable toolchain inputs against the published checksums
(cd third_party/osdi && sha256sum -c ../../scripts/osdi-inputs.sha256)

# Re-run C ABI layout + live .osdi descriptor probe
third_party/osdi/abi/osdi_abi_probe_04 \
  third_party/osdi/osdi/{resistor,psp103,psp103_nqs}.osdi

# Re-run ngspice-47 OSDI 0.4 oracle smoke decks (both PDK .lib and standalone flat deck)
ngspice -b third_party/osdi/decks/res_smoke.sp
ngspice -b third_party/osdi/decks/ihp_inv_smoke.sp
ngspice -b third_party/osdi/decks/ihp_inv_flat.sp
```
