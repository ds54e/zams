# Size the 61-MOS SAR for four decision margins

Point `ZAMS_OSDI_DIR` at the SG13G2 bundle containing the archived deck, PSP103 OSDI model and ngspice-47. Run from the workspace root.

```sh
cargo run --offline --release -p zams-cli --bin zams -- synthesize \
  --workers 16 --max-steps 50 --mc-2000 --out-netlist sized.sp
```

`dbeta` and `synthesize` run the same experiment. The design has one continuous sizing variable between 1 and 18. It multiplies the widths of all 61 MOS instances and all explicit capacitances, preserving matching and DAC weights. Length, finger count and multiplicity stay fixed. Each device's junction areas and perimeters are recomputed from its original diffusion depth. The resulting area and capacitance increase is the cost of this sizing strategy.

Each die has 122 independent standard-normal coordinates. At the original dimensions their standard deviations are 0.2 mV for additive DELVTO and 0.001 for additive FACTUO. Both decrease with the inverse square root of relative gate area. For each of the four decisions, HL-RF finds the threshold of the signed internal latch voltage. The design derivative differences two physical margins at the same standardized failure point and divides by the adjoint mismatch-gradient norm. The optimization uses the smallest signed FORM distance across the four decisions.

The input-referred white-noise limit is 0.25 LSB, or 293 µV for the 1.2 V, 10-bit converter. The estimate uses 16 repeatable noise trajectories from time zero and a centered 10 µV input perturbation to measure each strobe's gain. The noise mesh has implicit restart steps at most 10 ps wide and lands on the source edges. If the starting design exceeds the noise limit, a first SQP phase restores feasibility. The reported step count includes both phases and rejected trials.

With `--mc-2000`, the CLI freezes the dimensions before generating the independent holdout seed. Each ngspice transient uses one die for the full 80 ns. The check requires all four signed mean-to-standard-deviation ratios to reach 4 and every settled buffered differential to reach 0.6 V in the expected direction. It publishes the requested netlist after verification. Use `--mc-seed` with the printed seed to replay the draws.

The continuous-margin ratios and the observed count of failed dies answer different questions. Zero failures in 2,000 independent dies gives a one-sided 95% upper failure-probability bound of about 0.15%. The four-sigma estimate comes from the continuous margins.

## Recorded sizing run

The archived deck reached a common size multiplier of 18 in six SQP trials, including four noise-restoration trials. The worst FORM beta rose from 1.781519 to 5.812411. Estimated input-referred noise fell from 824.34 µV to 209.31 µV.

The independent ngspice-47 holdout used seed `1037146724718461097`. All four settled bits passed on all 2,000 dies.

| Conversion | Initial FORM beta | Sized FORM beta | Holdout signed mean / SD |
|---|---:|---:|---:|
| 0 | 4.8043 | 19.8862 | 20.6192 |
| 1 | 2.7622 | 11.4106 | 11.5865 |
| 2 | 4.0121 | 12.1961 | 12.4456 |
| 3 | 1.7815 | 5.8124 | 5.9087 |
