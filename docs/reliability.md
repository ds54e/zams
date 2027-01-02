# Reliability analysis

## Fixed-budget rare-event campaigns

For a synthetic standard normal, use a deck with `V1 out 0 {agauss(0,1,1)}` and `R1 out 0 1k`. Put a title on the first line. Run the following in the directory containing the deck.

```sh
zams study mc --high-sigma --netlist normal.sp --analysis dc --probe 'v(out)' \
  --spec 'v(out) < 6' --runs 4096 --seed 34 --threads 4 --campaign rare
```

The target is the joint probability of **any** specification failing at a point. Give both sides of a window as separate specs. Read `rare/report.json`. A verified estimate can exceed the design's allowed failure probability. Compare its upper confidence limit against the design requirement. A one-sided Gaussian 6σ tail is about 9.866e-10.

The pilot relinearizes the signed margin in independent Gaussian coordinates. DC and transient probes use mismatch sensitivities where available. For transient crossing time add `--threshold V` with a single voltage probe. For delay also supply `--trigger 'v(in)'`. The direction, occurrence and trigger options follow `mismatch tran`. Timing uses the TR-BDF2 mismatch mesh. For regenerative edges the solver can shorten the step below the `.tran` print interval and computes sensitivities on the accepted steps. Measurements and unsupported sensitivities use paired differences. Spectre uniform and truncated draws use inverse CDF mapping. Correlated Gaussian vectors require explicit unbounded truncation (`truncate tr=-1`).

After finding a boundary, the pilot checks both sides of up to 32 coordinate axes at 3, 4.5, 6 and 6.5 standard deviations. It also checks the opposite direction and 160 scaled Gaussian draws across both half-spaces. A failure outside all modeled half-spaces gives `unmodeled_region`. The geometric check allows for rounding at the boundary. The event still uses the exact comparison in each spec. A failed solve or non-finite required result takes precedence and gives `solver_failures`. Unresolved measurements that no spec uses do not affect high-sigma estimates or corner searches. These checks contribute no samples to the final estimate or its failure counts.

The final fixed sample uses an independent stream, 10% nominal draws and 90% split equally between shifted centers. Every component has identity covariance. Each failure contributes the nominal density divided by the full mixture density, divided by N. The report gives the failing-weight Kish ESS, a log-scale normal 95% interval and its width in Gaussian standard deviations. ESS below 50, width above 0.25, unresolved draws, unsupported laws or a failed pilot produce an inconclusive report and nonzero exit. The two failure bounds count every unresolved draw as passing or failing. Zero sampled failures alone cannot establish zero risk. A finite pilot can miss disconnected regions. Include known modes explicitly and validate against independent data.

Resume requires the same proposal, method, specs and budget. Choose N before running. Repeatedly extending a run until its interval meets a target invalidates nominal coverage. With `--scaled-sigma`, N is divided among unweighted scales 2, 3 and 4. The fit uses `ln P = a + b ln s - c/s²`. A zero count can prevent a fit. Extrapolation always exits inconclusive.

## AIS and SORM at a DC bias

Use `mc --method ais` for adaptive importance sampling or `mc --method sorm` for a local second-order reliability estimate. Both start from a strictly passing nominal design and use DC mismatch sensitivities. The default analysis is OP. With `--analysis dc`, each draw starts cold at the final bias of a single sweep axis.

```sh
cat > divider.sp <<'SPICE'
Diode-loaded divider
.option temp=27 tnom=27 reltol=1e-10 abstol=1e-15 vntol=1e-12
.param drive=agauss(0.9,0.05,1) mismatch=agauss(0,1,1)
Vin in 0 {drive}
Rtop in out {1000+6.25*mismatch*mismatch}
Rbot out 0 1k
Dload out 0 2.061153626686912e-13 0.025
.op
.end
SPICE
zams mc --netlist divider.sp --method ais --spec 'v(out) < 0.5' --runs 8192 --seed 34 --threads 4 --json
zams mc --netlist divider.sp --method sorm --spec 'v(out) < 0.5' --threads 4 --json
```

At 0.5 V the diode draws 100 µA. Writing the two independent standard normals as X and Y, failure requires X ≥ 4 + 0.075 Y². Integrating the conditional Gaussian tail gives about 2.4704e-5, or 4.0584σ.

Read one row per corner in `runs[0].table`. AIS finds one proposal center per spec and evaluates all limits on each sampled circuit. `p_fail` estimates the probability of any failure. `ci95_low` and `ci95_high` are approximate normal limits. `ess` measures all likelihood weights and `failure_ess` measures the failure contributions. `vrf` compares the estimated variance to crude MC at equal sample counts. A small failure ESS or a missed failure region can make the interval optimistic.

With one random parameter, AIS first finds all proposal centers. For each center at distance β from nominal, AIS checks its spec on the opposite side just inside that distance. AIS skips the check only if another center on the opposite side lies within β + 1e-8σ of nominal. A failed limit or an unresolved solve there withholds the estimate. A finite search can still miss a narrow failure region between probes.

SORM requires one spec and an isolated most probable point (MPP). `beta_form` is the distance to the MPP. `mpp` uses independent normal coordinates in `draw_labels` order, before applying correlation. `principal_curvatures` lists the signed curvatures of the failure boundary. `p_fail_sorm` and `sigma_sorm` use the Hohenbichler–Rackwitz correction. `p_fail_breitung` gives the other local approximation. Optional `--runs N` adds N adapted and N isotropic draws to check the approximation. Both methods include searches, paired DC solves and any sampling in `spice_solves`.

Use voltage, differential voltage or branch-current probes in `--spec`. These methods require positive spreads and a positive definite correlation matrix. They reject changes to draw sites or correlations, unresolved solves, deck assertions, RAW output, `--phase-counters`, `--min-yield` and full trial reports. Omit `--method` for ordinary MC.

## Randomized Sobol and multilevel Monte Carlo

Use `mc --method qmc` or `mc --method mlmc` to estimate one scalar mean per corner. Select a voltage, differential voltage or branch current with `--probe`. The default is OP. With `--analysis dc` each draw starts cold at the final bias of one sweep axis. With `--analysis tran` the probe is read at the stop time. Omit the probe to use a single `.meas tran` instead.

Both methods replay `gauss` and `agauss` expressions, Spectre statistics and optional independent `--source` variation with `--mean` and positive `--sigma`. Keep the draw sites and correlations fixed. A failed elaboration, failed solve, missing measurement or non-finite result aborts the run without a partial estimate. Use CSV or `--json` for one summary row per corner. These methods exclude full trial reports, RAW output, transient noise, deck assertions, `--phase-counters` and `--min-yield`.

### Scrambled Sobol nets

Use the [diode divider above](#ais-and-sorm-at-a-dc-bias) to estimate the output distribution and the probability of reaching 0.46 V.

```sh
zams mc --netlist divider.sp --method qmc --runs 1024 --replicates 8 --seed 34 --threads 4 --spec 'v(out) < 0.46' --json
```

`--runs N` is the total number of SPICE solves. QMC divides it evenly across `--replicates R` independent Owen scrambles (default 8, minimum 2). Each net needs at least two points and its size must be a power of two. This example uses 128 points per net. The solver supports up to 64 independent coordinates.

`standard_error` is the sample standard deviation of the replicate means divided by √R. The pooled `p05`, `p50` and `p95` use the ordinary MC summary interpolation. `p99` is the observation of rank ⌈0.99 N⌉ in sorted order. One optional `--spec` supplies the metric and adds `p_fail` and its replicate error `p_fail_se`. Zero observed failures can miss a rare tail.

`mc_standard_error` estimates the error of an ordinary MC mean with the same solve count. Its square is the pooled population variance plus the squared replicate error, divided by N. This accounts for dependence within each net. `vrf` is the squared ratio of the MC and QMC standard errors. A value above one favors QMC. A zero denominator leaves the ratio empty in CSV and null in JSON.

### Multilevel estimates

This inverter has independent threshold variations. The three levels cap transient steps at 32 ps, 8 ps and 2 ps. Each solve retains the deck's integration method, adaptive step control and stop time.

```sh
cat > inverter.sp <<'SPICE'
Loaded CMOS inverter
.param vtn=agauss(0.4,0.025,1) vtp=agauss(-0.4,0.02,1)
Vdd vdd 0 1.2
Vin in 0 PWL(0 0 80p 1.2)
Mn out in 0 0 nch W=2u L=1u
Mp out in vdd vdd pch W=4u L=1u
.model nch nmos level=1 vto={vtn} kp=100u lambda=0.02
.model pch pmos level=1 vto={vtp} kp=50u lambda=0.02
Cload out 0 40f
.options method=trbdf2 reltol=1e-4 abstol=1e-12 vntol=1e-6
.tran 2p 450p
.end
SPICE
zams mc --netlist inverter.sp --method mlmc --analysis tran --probe 'v(out)' --runs 192 --levels 3 --pilot 24 --seed 91 --threads 4 --json
```

`--levels` counts all models from coarse to fine (2 through 6, default 3). Each refinement divides the transient maximum step or the OP/DC Newton tolerances (`reltol`, `abstol`, `vntol`) by four. The finest settings come from the deck. Keep the step limit and relative tolerance fixed across draws. DC relative tolerances must stay below one. Some circuits converge to identical values at several levels. Their corrections have zero variance and the extra solves can cost more than ordinary MC.

`--runs N` budgets the work of N nominal fine solves. Work counts accepted transient steps or DC iterations (at least one per solve). One nominal fine solve calibrates the budget. A separate pilot of `--pilot P` draws per level (default 8, minimum 4) estimates variances and costs for allocation. The budget must also cover at least two fresh draws per level. Draw-dependent costs can change the realized work. `total_cost` and `spice_solves` include calibration, the pilot and both solves in each pair.

Read the level arrays in coarse-to-fine order. The first term is the coarse output. Each subsequent term is the difference of adjacent models on the same parameter draw. The sum of `level_means` estimates the finest model's expectation. Only fresh draws contribute to these means. The squared `standard_error` is the sum of each `level_variances` entry divided by its `level_samples` count. The approximate 95% interval covers sampling uncertainty.

`weak_error` is the absolute last mean correction, with sampling error `weak_error_se`. A `weak_error_within_se` of 0 means the correction exceeds the total sampling error. Check a tighter fine model if discretization matters. This diagnostic gives no bound on remaining bias. `estimated_speedup` compares work at equal sampling error using the fine pilot variance and mean cost. It includes all MLMC work and is undefined at zero estimated variance. Small pilots can make this comparison noisy.

## MOS1 aging sensitivities

Measure the change in output voltage of a [PMOS amplifier](../crates/zams-cli/examples/aging_mos1.sp)
after ten years at one DC bias.

```sh
zams aging --sens --netlist crates/zams-cli/examples/aging_mos1.sp --probe 'v(out)' \
  --device Mtop --lifetime 315576000 --param Mtop.w,Mtop.l,Vgate.dc,lifetime_s --json
```

Use built-in level-one MOS devices at a common nominal temperature, linear
R/C and independent DC supplies. The solver ages every transistor together.
`--device` selects which transistor's stress derivatives appear in the report.
The operating temperature comes from `--temp` or the deck in Celsius.
The law uses kelvin, seconds, amperes, volts and eV. The defaults are
illustrative. Supply coefficients calibrated for the process and stress range.

With `S(x) = ln(1 + exp(x))`, time `t` and polarity-normalized threshold `Vth`,
the fresh DC operating point determines both shifts.

* BTI adds `delta_vth = A_bti exp(-Ea/(kB T)) t^n S(|Vgs| - Vth)^gamma`.
  This makes signed PMOS VTO more negative under NBTI.
  For symmetric MOS1 devices, both this calculation and transient BTI use
  the lower-potential terminal as the NMOS source and the higher-potential
  terminal as the PMOS source. The choice follows the bias at each sample.
* HCI changes mobility by `delta_kp_over_kp = -A_hci t^n_hci |Id| S(|Vds| - Vds_min)^beta`.
  For parallel copies specified with `m`, use the total drain conduction
  current divided by `m` for `Id`. The aged KP must remain positive.

`summary.delta_metric` is `aged - fresh` in volts after a new operating point
solve. `summary.degradation` lists both shifts and the aged VTO and KP for each
device. Sensitivities propagate the effect of geometry and bias on fresh
stress. Use `--metric delta_vth` or `--metric delta_kp_over_kp` to rank by
the selected device's shift. The [ranking and normalization](pmic.md#converter-sensitivities)
also apply here. MOS axes are per instance and use effective SI dimensions
and nominal card values. Use the transient SOA workflow below for a thermal
history or a time-dependent drive.

## Dynamic limits and aging

Use `.assert v(g,s) 1.2` for an absolute limit, `.assert v(g,s) max=1.2` for a signed ceiling or `.assert v(g,s) min=-0.3` for a signed floor. `sim --soa` reports the resolved peak, time and verdict. Mandatory assertions exit nonzero on excess or unknown time resolution, including when a command-line probe overrides advisory `.soa` cards. This applies to each transient MC trial and to netlist runs with `wave four`, `wave fft`, `mismatch tran` and transient `sens` with or without `--design`.

The same transient checks apply to `osc --sens`, `swcap` and the full input
deck for `pdk rc --method pod-deim`. For `rf --pll-noise`, each supplied
filter, charge pump and VCO deck is checked at its nominal bias.
`study pss` checks each corner at the requested tuning points.

For [design sensitivities](sensitivity.md#design-sensitivities), the requested design point must satisfy all `.assert` and `.biaschk` cards. A violated assertion gives exit 1 even when `sens --design` prints results on stdout.

`.assert` and `.biaschk` require a `.tran` analysis. A direct run evaluates
these limits on the transient even when the deck also requests `.op`, `.dc`,
`.ac` or `.noise`. When a source specifies both a DC bias
and a waveform, the operating point uses the bias and the assertion uses
the waveform. The check covers the full transient even with
`noise --sample-phase`, `noise --tdnoise` or `stb --loops`.

The assertion replay in `sim` includes
capacitance added by `--cmin`. Both `sim` and transient `mc` reject `.assert`
with `.trannoise` or `--noise-fmax` because the replay omits noise. Use
`wave soa` to check the recorded samples of a noisy waveform.

Co-simulation and its MC trials reject
`.soa` and `.assert` because the SOA replay cannot reproduce digital feedback.
Direct and batch runs include monitor results under `runs[].soa` in JSON.
An advisory `.soa` excess keeps the run successful. A mandatory violation
or unknown verdict retains measurements and exits 1.

Time-varying drives and released initial charge or flux can hide a narrow
nonlinear peak. A replay can prove an excess. Otherwise stress can remain
unknown even with storage. Ideal DC, pulse and piecewise-linear sources
constrain their terminal voltages independently of load current.
In `mc`, a failed or unknown assertion leaves scalar measurements unresolved.

Transient `pvt mc` campaigns record `assertion_failures` and `assertion_unknown`
separately from `solver_failures`. Both prevent a trial passing joint yield.
Reports include the solved metrics. The command exits nonzero after publishing
the reports, including on resume.

Nonlinear switching can hide a peak even with capacitors or inductors present. SOA replays switching intervals separately. A measured excess fails. A response without a time-resolution bound stays inconclusive even after refinement. Directly imposed voltages with known forcing retain their source resolution checks.

Run `zams sim --soa --netlist stress.sp --aging law.txt --thermal-history die.csv` for one MOS instance in a single transient. The following synthetic coefficients illustrate the file format only. Supply calibrated values and validity bounds for the device.

```text
device=M1
mechanism=BTI
polarity=nmos
A=0.2 V/s^n
Ea=0.025851999786435 eV
gamma=1 1/V
n=0.5 1
Vmin=0 V
Vmax=2 V
Tmin=250 K
Tmax=400 K
lifetime=1 s
```

The BTI rate is `A exp(gamma |Vgs| - Ea/(kB T))`. Recovery is off by default. HCI uses `|Vds|` and multiplies the rate by the magnitude of the measured drain current. Set `mechanism=HCI`, give A in `V/A/s^n`, and add `current=i(Vsense)`, `Imin=0 A` and a calibrated `Imax` in A. Connect the sense branch in series with the drain. A, Ea and gamma must be positive and `0 < n <= 1`.

To enable BTI recovery, append all three calibration fields to the BTI file. For example, use the following synthetic values.

```text
recovery_fraction=0.4 1
recovery_beta=2 1
vth_stress_threshold_v=0.5 V
```

Only time with `|Vgs| > vth_stress_threshold_v` contributes to damage. The report gives the stressed fraction of mission time as `alpha`. For positive duty, the solver multiplies the shift `D^n` by `recovery_factor = 1 - recovery_fraction * (1 - alpha)^recovery_beta`. At zero duty the damage and shift are zero. The fraction must be in `[0, 1)`, the exponent positive and the threshold nonnegative.

For lucky-electron HCI, keep the HCI current probe and bounds, remove `gamma` and replace the mechanism and A. The following example includes the three additional parameters.

```text
mechanism=hci_lucky
A=0.2 V^(1/n)/A^m/s
b_field_v=0.42 V
vdsat_v=0.4 V
m_current=1 1
```

Here `m` denotes `m_current`. A, the field coefficient and current exponent must be positive, and the saturation voltage must be nonnegative. Ea may be negative. Above saturation the solver integrates `A |Id|^m exp(-b_field_v / (|Vds| - vdsat_v) - Ea/(kB T))` directly. The rate is zero at or below saturation or with zero current. Calibration bounds apply even during inactive intervals. The projected shift magnitude is `D^n`.

Use regular files up to 64 MiB for the law and 256 MiB for thermal history, so save piped data to a file first. Use CSV headed `device,time_s,temperature_K` with strictly increasing samples for the named device from zero through stop. Temperatures are absolute kelvin and interpolated linearly. Alternatively use `device,ambient_K,rth_K/W,cth_J/K,power_W` with a single device row to solve a die tile on the live mesh with user-specified heat input. This one-way thermal model assumes constant dissipated power.

To model heat spreading between devices, list up to 256 zones and 2048 couplings:

```text
zone,ambient_K,rth_K/W,cth_J/K,power_W,couple_to,rth_couple_K/W
M_hot,300,100,1e-8,0.5,M_vic,50
M_vic,300,100,1e-8,0,,
package,300,10,1e-3,0,,
M_hot,,,,,package,20
```

Each zone has one row with its resistance and capacitance to ambient and its constant heat input. A zero `cth_J/K` omits storage. `couple_to` and `rth_couple_K/W` optionally connect it to another zone. Leave the four zone fields empty to add another coupling. List each pair once, in either order. Coupled zones may have different ambients. One zone must be named after the aging law's `device`, which ages at that zone's temperature. Other names are free, and power is not taken from the electrical solution. All zones are solved together with the circuit transient. Run once per law to age several devices.

For BTI and standard HCI the integrand is `r^(1/n)`. All three mechanisms use adaptive Gauss–Legendre quadrature on accepted steps and scale the integral by lifetime divided by simulated duration. This assumes repeated stress cycles. Quadrature accuracy applies to the dense trajectory. If the solver cannot resolve the transient drive, aging reports `time_resolved=false` and `UNKNOWN` and exits nonzero even without assertions. Treat any reported numbers in that case as diagnostic only.

For accumulated damage `D`, the reported `delvto` is the signed increment applied to increase the magnitude of the threshold voltage. Its sign depends on how the model uses the shift.

| Model | NMOS | PMOS | Where the shift is added |
|---|---|---|---|
| MOS1 (level 1) | `+D^n` | `-D^n` | Signed `VTO` |
| Berkeley BSIM4 (levels 14 and 54, `bsim4_ecl` or `bsim4`) | `+D^n` | `-D^n` | Signed `VTH0` |
| PSP103 (level 103.6, `psp103va`, `psp103tva` or `pspnqs103va`) | `+D^n` | `+D^n` | Polarity-normalized flat-band voltage `VFB_T` |

The aging law's `polarity` must match the device even when both polarities use the same sign. Aging rejects other descriptors, including BSIM-CMG, because their `delvto` sign has not been verified. The aged simulation adds the increment to the effective fresh shift, including the `delvt0` alias. MOS1 adds the model and instance shifts. For OSDI devices, an instance value overrides the model default, even when the instance specifies zero. Native models must support the instance parameter. Check both fresh and aged results. Only mandatory assertions determine the limit exit status.
