# Zams

[![Public CI](https://github.com/ds54e/zams/actions/workflows/public-ci.yml/badge.svg?branch=main)](https://github.com/ds54e/zams/actions/workflows/public-ci.yml)

Zams is an open-source analog and mixed-signal circuit simulator written in Rust. It ships as a single binary that runs offline, with BSIM4 built in and compiled Verilog-A models loaded through OSDI. You can run an existing SPICE netlist and compare the results with ngspice.

It supports standard SPICE, periodic/RF, statistical, and sensitivity analyses. It works with open-source PDKs, accepts a subset of Spectre syntax, and supports co-simulation with external HDL simulators.

## Quickstart

Download and unpack a prebuilt binary from the [latest release](https://github.com/ds54e/zams/releases/latest), then run:

```sh
./zams demo               # built-in demo: no input files, no PDK
./zams your_circuit.sp    # run a SPICE netlist you already have
```

## Status

Zams is pre-1.0. Results are checked against ngspice, not silicon, and dialect coverage is partial. Confirm critical designs with a simulator your foundry supports. If Zams and ngspice disagree on a circuit, please open an issue with a minimal netlist.

## Documentation

- [CLI](docs/cli.md): commands, output formats, and building from source
- [Open PDKs](docs/pdk.md): supported kits, OSDI setup, and qualification
- [Simulation limits](docs/limits.md): modeling, dialect, and solver restrictions
- [Benchmarks](docs/benchmarks.md): methodology and measured results
- [All docs](docs/README.md): guides, RF, co-simulation, and examples

---

[Changelog](CHANGELOG.md) · [Contributing](CONTRIBUTING.md) · [Security](SECURITY.md) · [Third-party notices](THIRD_PARTY_NOTICES.md) · [Apache-2.0](LICENSE)
