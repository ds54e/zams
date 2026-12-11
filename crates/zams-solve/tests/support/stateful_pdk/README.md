# D2-B5 transient references and tuning

Run `cargo test --offline -p zams-solve --test stateful_pdk -- --nocapture` with `ZAMS_OSDI_DIR` pointing to the archived OSDI bundle. The test sweeps SpiceTrap and TR-BDF2 at ¼, ½ and 1 times the deck's maximum step. It keeps the deck's initial step and tolerances. The two objectives are the total number of active native evaluations after initialization (including retries) and the largest absolute voltage error at the reference times across the training decks. A point dominates another if it is at least as good on both objectives and strictly better on one.

| Dataset | Model and temperature | Probe and sampling grid |
| --- | --- | --- |
| Training | IHP SG13G2 TT inverter, PSPNQS103VA with one collocation point, 27 °C | V(out), every 5 ps through 320 ps |
| Training | SKY130 bottom-junction parameters in diode_lim, 30 °C | V(a), every 10 ps through 1 ns |
| Validation | IHP SG13G2 FF inverter, PSPNQS103VA with three collocation points, 125 °C | V(out), every 5 ps through 320 ps |
| Validation | Archived diode_lim card, −40 °C | V(a), every 10 ps through 1 ns |

The SKY130 case maps the nominal area terms of `sky130_fd_pr__diode_pw2nd_05v5` to the limiter fixture for a 1 µm² junction. It uses the emission coefficient, saturation current, junction capacitance, built-in potential and grading coefficient. The fixture supplies its own smoothed depletion-charge law, zero transit time and the archived external RC load. Coverage is limited to this reduced junction model. [SkyWater model card, blob aa6aabe6](https://foss-eda-tools.googlesource.com/skywater-pdk/libs/sky130_fd_pr.git/+/refs/heads/branch-0.10.0/cells/diode_pw2nd_05v5/sky130_fd_pr__diode_pw2nd_05v5.model.spice)

## Reference generation

The TSV files contain ngspice-47 voltages. For the inverter, start with `oracle/decks/psp103_inv_tran.sp`, use the indicated flattened IHP corner card, change each model type to `pspnqs103va`, set `swnqs` to the point count and load `osdi/psp103_nqs.osdi`. For the diode, start with `oracle/decks/diode_lim_tran.sp` and apply the card values in the test. Set the indicated operating temperature, retain `tnom=27`, and run the reference deck at `reltol=1e-6` with `method=trap`. Use `tran 0.1p 320p` or `tran 0.1p 1n` respectively. Write the probe with `wrdata`, `wr_singlescale` and `numdgt=17`, then linearly interpolate its accepted timepoints onto the grid. The test reads these fixtures offline.

Additional PDKs can participate in tuning through `ZAMS_PARETO_DECKS`, an OS path list of trusted transient SPICE decks. Each deck supplies its own model libraries, a node named `out`, and a sibling `.tsv` of reference samples starting at zero. The last sample defines the simulation horizon.

## Measured selection

The sweep selects the lowest-work Pareto point within a 2 mV sampled-error budget, then applies it to the two validation decks. For the bundled training set, SpiceTrap at the deck maximum (10 ps for the inverter and 20 ps for the diode) used 1,019 native evaluations with 1.3344 mV worst sampled error. On the FF inverter the error was 0.9579 mV, and on the cold diode it was 0.2727 mV. For a tighter error budget, TR-BDF2 at ¼ step gave 0.0407 mV training error in 4,066 evaluations.
