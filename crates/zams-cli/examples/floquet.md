# Floquet stability

From the workspace root, compute the spectrum of a 16-tile RC ring using the supplied four-tile cell.

```sh
cargo run --offline -p zams-cli --bin zams -- floquet \
  --netlist crates/zams-cli/examples/floquet_rc.sp \
  --period 1n --seam x3,x0 --cells 4
```

The cell deck must close its last tile onto its first through the specified reciprocal link. The solver applies opposite phase shifts to the two off-diagonal Jacobian entries. These entries must contain only stamps from the inter-cell link. Use a forcing waveform that repeats from the start of the analysis and a strobe clear of pending digital transitions. The solver advances the cell to stroboscopic closure once and applies its one-period map at each allowed wave number. A positive growth rate indicates instability. For the RC example the command reports four multipliers in each of four sectors.

## PSP103 ring

```sh
cargo run --offline --release -p zams-cli --bin zams -- floquet ring --osdi-dir /path/to/third_party/osdi
```

The benchmark uses four clock phases, PSP103 shunts and resistive tile coupling. It repeats the experiment with a regenerative transconductance at each cell boundary. For both circuits ngspice-47 runs the expanded 16-tile ring twice with opposite localized current pulses. The difference cancels the nominal periodic waveform. A spatial Fourier projection at two strobes ten periods apart gives the transient growth rate in each sector. The command checks each dominant rate against a 5% relative tolerance. The model bundle can also be selected with `ZAMS_OSDI_DIR`.

## Charge-pump loops

```sh
cargo run --offline -p zams-cli --bin zams -- floquet cp-pll --current-range 50,250
cargo run --offline -p zams-cli --bin zams -- floquet dll
```

Both benchmarks use Icarus Verilog to execute a two-flop phase/frequency detector with asynchronous reset. Simulated reference and feedback edges drive its pins. Its signed UP/DN pulse area deposits charge on a 1 pF capacitor each 10 ns period. The swept parameter is pump current in µA.

The CP-PLL benchmark uses a unity-feedback, period-commanded oscillator. Its next period is the reciprocal of its tuned frequency. The sampled PI filter sums capacitor voltage and the drop across 10 kΩ due to mean pump current over the cycle. The oscillator gain is 100 MHz/V. The DLL benchmark uses a voltage-controlled delay with a slope of −10 ns/V. These are behavioral sampled-control models around lock.

At each trial current, centered one-period perturbations of the locked state give the Floquet map, including the effect of SV edge timing on charge. Its spectral radius crosses one at the predicted threshold. A separate bisection runs the nonlinear bench for up to 64 periods from a finite perturbation. It checks for escape from lock or an increasing stroboscopic amplitude above timing resolution. Both searches require a stable lower current and an unstable upper current. The command prints the two current brackets and fails if their worst-case relative difference exceeds 5%.

`zams floquet --demo` runs the PSP103 ring and both SV loops.

The default Floquet integration tests exercise all 16 RC modes and both SV loops. They require `iverilog` and `vvp` on `PATH`. To include the live PSP103 ring comparison, set `ZAMS_OSDI_DIR` to the installed bundle and run the full suite.

```sh
cargo test --offline --release -p zams-cli --test floquet -- --include-ignored
```

## Forced shooting, PAC and PNoise

These commands use a supplied forcing period and the fixed BE or TR-BDF2 mesh from a transient deck. Start at a phase where the excitation repeats. Use `--start` for sources with a delayed onset. The PSS output contains one closed period, and the diagnostic reports the number of Newton corrections and the scaled endpoint mismatch.

```sh
deck=crates/zams-cli/tests/analysis
cargo run --offline -p zams-cli --bin zams -- pss --netlist "$deck/forced_tank.sp" \
  --period 1 --method trbdf2 --probe 'v(out)'
cargo run --offline -p zams-cli --bin zams -- pac --netlist "$deck/pac_mixer.sp" \
  --period 1 --source Vin --frequency 0.37 --sideband -1 --probe 'v(out)'
cargo run --offline -p zams-cli --bin zams -- pnoise --netlist "$deck/pnoise_sampler.sp" \
  --period 1 --frequency 0.1 --readout sampled --probe 'v(out)'
```

PAC reports the complex Fourier coefficient at the signed frequency `f + k/T` and the complex small-signal value at the initial strobe. Shooting and HB use the same excitation rules. `--source NAME` drives only that source with unit amplitude and zero phase. Otherwise, any Spectre PAC declaration selects the deck-wide `pacmag` and `pacphase` values. Undeclared sources are inactive, and even `pacmag=0` disables AC fallback. Only decks without PAC declarations use AC phasors. If all drives are inactive, set a nonzero magnitude or use `--source NAME`. An active drive can still yield zero transfer.

PNoise assumes a stable orbit and reports one-sided output power per hertz. The default `average` readout measures the continuous output. The `sampled` readout measures the output at the strobe once per period. Integrating its spectrum from DC to `1/(2T)` gives the sampled variance. Refine the transient step to resolve the circuit dynamics, switching waveform and frequencies of interest. Sources may have periodically varying white density. A model containing a flicker source produces an error.
