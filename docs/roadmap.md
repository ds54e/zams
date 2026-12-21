# Zams roadmap

The [changelog](../CHANGELOG.md) covers shipped releases. Single-circuit FastSPICE speed work is targeted at `v0.11.0` and frozen afterward (guarded by regression gates through `v1.0.0`), while `v0.12.0`–`v1.0.0` focus on open-PDK coverage, incremental CI verification, and differentiable analysis. All figures below are targets, not results.

## v0.11.0 to v1.0.0

| Version | Theme | Planned deliverables | Target exit criterion |
| --- | --- | --- | --- |
| **v0.11.0** | **20× FastSPICE** | Event-driven CCC latency, deterministic partition layout, open bug-issue closure | SKY130 SAR PEX (`b01_4conv.sp`) `≤ 29.57 s` (`20×` vs `ngspice-47` KLU 1T `591.49 s`), `0.0 LSB`, `0 ULP` across `{1, 12, 20}T` |
| **v0.12.0** | **Open-PDK Qualification** | SKY130 / GF180MCU / IHP SG13G2 devices & corners used by a fixed public corpus, OSDI `0.5` behavioral gaps closed, `zams check` (`PASS` / `FAIL` / `INCONCLUSIVE`) | Pre-locked 3-PDK primitive suite + public design corpus run unedited and match `ngspice-47` within stated tolerances |
| **v0.13.0** | **Incremental AMS** | Content-addressed checkpoint & prefix/partition cache (`zams check --incremental`, `--verify-cold`) | Localized SAR RTL/analog edits re-verify in `≤ 10%` of cold runtime with `0 ULP` vs cold run; `0/100` stale-cache hits |
| **v0.14.0** | **Transient Sensitivities** | Checkpointed transient/periodic adjoint gradients (`cx`/`ax` smooth & crossing `.meas`), stable `why` / `margin` / `reproduce`, out-of-tree Python & MCP | Gradients match fixed-grid central differences within `1e-4` on the benchmark suite; `100%` cold replay of counterexamples |
| **v1.0.0** | **Stability Contract** | No new features; SemVer-frozen CLI, JSON, `XWF2`, and checkpoint formats; written determinism contract & public silicon comparisons | Corpus × PVT with zero skips, `0 ULP` across thread counts, and 30 days with zero P1 or determinism regressions |

## Post-1.0

- **Large-scale multi-rate FastSPICE**: Asynchronous multi-rate CCC scheduling and hierarchical partitioning for `50k–1M+` node circuits.
- **Reach & ecosystem**: 4-state / `wreal` / `EEnet` pure-Rust `veryl-cosim` & `celox-cosim`, FinFET (`BSIM-CMG`) optimization, FastSPICE-aware adjoints, out-of-tree Python `zams-char` (Liberty `.lib`), and Zams-verified shuttle tapeouts.

*Out of core scope: full-chip power-grid IR-drop (`zams pdn`), GPU sparse transient solver, built-in GUI/waveform viewer.*
