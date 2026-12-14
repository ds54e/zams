# LDO load steps measured by a 61-MOS SAR front end

Run from the workspace root with the archived SG13G2 OSDI bundle installed under
`third_party/osdi`, or set `ZAMS_OSDI_DIR` to the bundle's absolute path.

```sh
cargo run --offline --release -p zams-cli --bin zams -- multiverse --demo > branches.csv
```

The LDO model has a 10 Ω output resistance and 100 pF of decoupling. Its
reference ramps from 0.5 V to 1.2 V. A separately powered IHP SG13G2 PSP103
SAR front end samples the divided output and makes one midscale comparison
per branch. The 61 MOS devices belong to the SAR front end. The circuit and
clock waveforms are in [the demo deck](multiverse_ldo_sar.sp).

The CLI checkpoints the transient at 8 ns. Each worker restores that state
and ramps a shunt load over 50 ps. There are 16 final conductances from
1.5625 to 25 mS and 32 onset times from 8 to 9.55 ns. Sampling ends at
11.55 ns, the DAC receives the midscale trial at 12 ns, and the comparator
clock rises at 14 ns. At 17 ns the CLI records the LDO output voltage and
the comparator differential voltage. A positive difference gives decision 1.

CSV rows arrive in completion order. Use `branch` to join runs across worker
counts. `load_s` is shunt conductance in siemens and `onset_s` is time in
seconds. For each of the 16 IDs `floor(i * 511 / 15)` with `i = 0..15`, the
CLI launches ngspice-47 from time zero with the same PWL load conductance.
It prints the cold measurements on stderr and exits with an error if a bit
differs or either voltage differs by more than 0.5 mV.

Use `multiverse --help` for the equivalent sweep on a custom transient deck.
