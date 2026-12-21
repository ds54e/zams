# Zams co-simulation runner core

This standalone Rust workspace uses only the standard library. An HDL runner
implements `DigitalBackend` and calls `run_stdio(load)`. The loader receives
`Design { lang, engine, top, sources, sv_sources, include_dirs, defines }` and returns a fresh deterministic instance.
Use `run(args, input, output, load)` for buffered streams or tests. Arguments
exclude the executable name. The loader owns HDL compilation and source checks.

The included binary exercises the protocol with a built-in eight-bit rising-edge
register named `Dff` with active-low asynchronous reset. It takes no source files.
Run these commands from this directory.

```sh
cargo test --offline --locked
cargo run --offline --quiet -- --protocol
cargo run --offline --quiet -- --emit-ports --top Dff
printf 'step rst_n=1 d=42 clk=1\nsave_state\nquit\n' |
  cargo run --offline --quiet -- -s Dff --stdio
printf '0010101011\n0\n' |
  cargo run --offline --quiet -- -s Dff --event --stop 0 \
    --a2d clk:1 --a2d rst_n:1 --a2d d:8 --d2a q:8
```

## Dual-protocol runners

Celox and Veryl implement `TypedBackend` and call `run_dual_stdio`.
They default to `ZAMS_COSIM_RUNNER_V2` and use `--protocol-version 1`
for the V1 modes below. Both share binding validation, capability
negotiation and the Sense/Drive loop. See the [V2 wire format](src/wire_v2.rs)
and [host and runner handshake](src/bridge.rs).

## V1 wire contract

`--protocol` prints `ZAMS_COSIM_RUNNER_V1` without loading a design.
`--lang sv|veryl|mixed` overrides inference. Mixed designs take positional
Veryl sources and one or more `--sv-source PATH` options in compilation order.
With no explicit language, `--sv-source` selects mixed mode.
`-f FILE` (alias `-F`) prepends SV files, include directories and definitions from a
filelist. Nested lists use the declaring list’s directory for both flags.
The CLI accepts repeated `-I DIR` / `--include-dir DIR` and
`-D NAME[=VALUE]` / `--define NAME[=VALUE]` for SV and mixed designs.
`--engine interp|jit|auto` defaults to `auto`. The loader resolves the
execution policy independently of the design identity.
`--emit-ports` prints one ANSI module
declaration. Use `--top TOP` or `-s TOP`. The bridge uses printable ASCII,
single spaces and LF. Its first public tick is zero.

| Phase | Runner writes | Host replies |
| --- | --- | --- |
| OPEN | `ZAMS_COSIM T` | Exact-width sense bits |
| DRIVE | `ZAMS_COSIM T DRIVES [BEFORE IMMEDIATE] [STROBE CODE]` | Absolute deadline, or `0` with `--period P` |
| Private renewal with `--renew` | `ZAMS_COSIM T RENEW` | Another deadline |

A public deadline must advance through `--stop T` and repeat the stop tick
on the final ACK. Sampled ticks advance by the positive period and clip to
stop. In event mode `--renew` advertises `ZAMS_COSIM_RENEW_V1` before OPEN.
A negative grant advances to its absolute value strictly before stop without
sampling or committing.

Bind every input once with `--a2d NAME:WIDTH` and selected outputs with
`--d2a NAME:WIDTH`. Each binding is 1–64 bits. The first binding occupies
the least significant bits of a bus printed MSB first. Backends supply
numeric words with the right bound as the least significant bit. For
`[0:63]` that bit is index 63, and for `[63:0]` it is index 0. An empty
bus is `0`. An X, Z or out-of-range sampled word aborts the session.

The initial inputs are zero. Each delivery settles the new levels, commits
all triggered updates together, then settles again. The backend receives
`Edges` on every delivery, including clockless reset assertions. The
`rising`, `falling` and `async_reset` queries require one-bit inputs. Use
`async_reset` for the assertion trigger and the current level for priority
on a clock edge. `--split` appends the drives before delivery and after the
first settle. `--adc STROBE CODE` appends the final scalar and 1–53 bit code.

## Standalone pipe

`step [NAME=UINT ...]` holds omitted inputs. It and `outputs` print settled
decimal outputs in declaration order. `save_state` prints `state HEX` only
if every output is known and in range, including before the first step.
`restore_state HEX` replays every complete input vector into a fresh instance,
checks the corresponding DRIVE words and prints the restored outputs.
Use a stable `design_id` that changes with source or backend semantics. The
versioned journal also checks language, top, port layout and a corruption
checksum. The standalone command limit is 64 MiB including the hex image,
excluding LF. Event mode streams frames without retaining this journal.
`quit` or EOF between commands ends the pipe.
