# Zams roadmap

The [changelog](../CHANGELOG.md) covers releases through `v0.6.2`. The milestones below are development targets. Each includes a way to check progress on a real circuit.

## v0.6.3 through v1.0.0 planned milestones

| Milestone | Planned work | How to evaluate it |
| --- | --- | --- |
| `v0.6.3` | **Zero-Edit Drop-In** for existing SPICE and Spectre flows | Run unchanged open-PDK decks with their original includes, model sections and measurements. Compare the results with reference runs and identify unsupported statements by file and line. |
| `v0.6.4` | **Large-PEX/RC speedup** for extracted transient simulations | Time the same SAR and RC-heavy decks with and without condensation on an idle host. Check code and edge errors against ngspice and verify 1-thread and 20-thread waveform hashes before considering a default change. |
| `v0.7.0` | **Single-module mixed D+A** in one Verilog-AMS `.vams` file | Run a module with digital events and an analog block. Compare crossings, event order and restored trajectories with the equivalent split design. |
| `v0.8.0` | **Cell characterization** with `zams char` and Liberty `.lib` export | Sweep input slew and output load for an inverter and a NAND cell. Read the library into a timing tool and compare delay and transition tables with independent transient measurements. |
| `v0.9.0` | **6T SRAM and transient Monte Carlo (MC)** | Measure read stability, write success and access time across mismatch trials. Replay failing seeds and compare distributions with a reference simulator. |
| `v0.9.1` | **2D PDN IR-drop** with `zams pdn` | Solve a loaded resistive supply grid. Compare node voltages, worst-case drop and source currents with a SPICE DC solution of the same grid. |
| `v1.0.0` | **Stable release** for the qualified workflows | Reproduce the published examples and benchmark reports on supported release platforms. Document compatibility guarantees, tolerances and known limits for each stable workflow. |

Further RF work, including multi-tone harmonic balance preconditioning and large extracted RF blocks, is deferred until after `v0.9`.

## Proposing work

A useful proposal names a circuit, an independent reference, and a measurable acceptance criterion. See [limits](limits.md), [contributing](../CONTRIBUTING.md) and [GitHub Discussions](https://github.com/ds54e/zams/discussions).
