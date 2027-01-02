# Changelog

**Interface stability.** Before 1.0, CLI options, JSON schemas and runner protocols may change between releases. Pin the Zams version for automation.

## [0.84.0] - 2027-01-02

- **DC operating points and parasitic extraction (PEX).** The solver applies layered canonical passive reduction to weak blocks. The 1C check uses outward-rounded intervals to verify the reconstructed solution against the original operator. Rank vetoes survive retries, and OSDI BSIM4 access contacts use the same `access_kcl_rows` checks as built-in devices.
- **Strict sparse LU rank checks.** For eligible blocks with a reciprocal condition estimate above `256 × ε` and at or below the rank threshold, the solver can clear a rank veto if three contraction probes pass. The weakest-pivot, common-mode and alternating-sign probes must each recover the input direction within 1/8 in the infinity norm. This checks only the sampled directions. DC adjoint verification also uses the strict policy.
- **DC diagnostics and regression tests.** Structured `dc_attempts` records show which candidates failed, which rank checks ran and how the solver released temporary shunts. Tests vary the ground reference of an isolated supply and verify that rejected steps and snapshot replay retain each piecewise-linear corner exactly once.
- **Transient comparisons.** The internal test harness merges the sample times of two piecewise-linear current traces and splits intervals where their difference changes sign. It integrates `∫|ΔI|dt` exactly for those traces and measures peak cumulative charge drift. Regression matrices cover an amplifier with extracted RC loads and a hysteretic 555 timer.
- **CLI contracts.** Commands handle flags and exit codes consistently across usage errors, invalid inputs, solve failures and write failures. Campaign and profile output checks prevent file collisions. Study diagnostics preserve the underlying input error and identify the affected corner.
- **Source waveforms and RPC.** The CLI and RPC expand scoped `.func` calls before normalizing independent-source `SINE` waveforms, preserving scalar calls. Full G-INV-4 coverage includes parameter overrides, conditional branches and equivalent waveform expressions.

## [0.83.0] - 2027-01-02

- **Solver and linear algebra.** Helix LU stages four target columns in ascending pivot order. The staged factors match the scalar reference at 0 ULP. GMRES can reuse an earlier LU factorization only within the configured coefficient range. It checks the current matrix in both the 1-norm and infinity norm and falls back to refactoring if certification fails.
- **Harmonic balance and RF.** Apply one `RELTOL` truncation limit across HB and RF solves and scale roundoff by the signals coupled to each equation (#2252, #2276, #2265, #2266, #2295, #2398). Hot-S falls back to finite differences for unresolved responses and scales its checks by local loads (#2296). Stop the QPHB IP3 sweep once both intercepts resolve (#2297). Use current continuation in the resonator arm for strong CMOS inverters (#2251).
- **Periodic steady state and oscillators.** Certify Floquet stability on the finite subspace allowed by circuit constraints (#2347, #2376, #2285). Check shooting closure against the Newton correction, propagate charge defects through the period and resolve diode recovery at switching events (#2245, #2379, #2253). Refine oscillator meshes when solutions disagree beyond roundoff and separate tuning derivatives from white noise projection (#2250, #2278, #2277).
- **Verilog-A and OSDI.** Preserve loop indices written by typed event headers (#2397). Retry OSDI probes that encounter stop guards and retain finite derivative mismatches when finer probes stop (#2348, #2247). Account for implicit charge returns alongside coupled storage (#2373) and preserve native charge constraints when projecting jumps (#2377).
- **Device noise.** Preserve shared and bias-scaled OSDI noise drives (#2249). Project PSP103 non-quasi-static white noise alongside local flicker noise (#2248) and scale the contribution of the private gate pole in clocked noise analysis (#2400).
- **Startup, studies and controls.** Use deck nodesets for LDO and converter bias solves (#2359) and transient startup for direct `.four` analysis (#2372). Validate the saved capture grid before rescoring a resumed study (#2386). Replay parameter changes across mixed `reset` and `alterparam` commands and reject unsupported guarded combinations in either order (#2361).
- **Waveforms and sensitivity.** Decode printable Latin-1 in RAW and PSF metadata and reject embedded line breaks (#2391). Bind digital pin expressions to recorded waveform columns (#2392). Flag unsupported plain BJTs during noise sensitivity compatibility checks (#2358).
- **Digital co-simulation.** The Verilator DPI backend is retired. Selecting `--digital-backend verilator` now returns an error before loading HDL or checkpoints. Celox, Xezim and Icarus remain supported. Xezim UDN pads default to portable lowering, with native checks isolated. Drive events set cancellable co-simulation deadlines (#2237, #2236).
- **Ports and sampling.** Limit Celox boundary ports to the top scope and check modports and clock-qualified Veryl declarations (#2328). Keep separate driver slots across portable Norton generate loops and check EEnet capacitance (#2264). Validate ADC edges against a single quantized sampling clock (#2238).
- **Continuous integration.** The documentation job checks that the previous push commit is an ancestor of `HEAD` before using it as the replay base. After a history rewrite, it falls back to a common ancestor or an earlier tag.

## [0.82.0] - 2027-01-02

- **Solver determinism.** Reuse sparse linear solver structures and BSIM4 Jacobian plans, and refine deterministic math kernels. Equilibrate LU pivot comparisons using terminal column magnitudes while preserving rank warnings (#2307, #2354). Check coupled inductor groups for passivity with sparse LDLᵀ factorization (#2355). Saving and restarting a transient preserves the accepted trajectory at 0 ULP (#2294).
- **Transient accuracy.** G-INV-1 checks that a zero-current source or passive measurement leaves the solution unchanged (#2346). Scale supply currents against local returns, account for floating DSPF capacitance and check dense current integrals against stored charge (#2273, #2308, #2389). Refine step control for reverse-biased diodes and delayed line pulses, recover cascode rail currents and diagnose comparator chatter (#2387, #2388, #2344, #2293).
- **Switching and jumps.** Preserve state constraints at startup, bound diode updates and refine active LC transitions (#2256, #2257, #2258). Align source and digital edges with analog breakpoints and capture both sides of switch events (#2260, #2261, #2316). Account for voltage impulses and switched loads while preserving floating rectifier charge and winding constraints (#2378, #2381, #2382, #2383, #2399).
- **DC and transient convergence.** Follow saturated amplifiers, diode clamps and MOS1 cascades through DC iteration (#2380, #2259, #2353). Bound junction charge roundoff, preserve floating return currents and recover isolated MOS folds (#2242, #2244, #2255). Check independent current balances and weak diode paths, and retain local error checks across charge slope changes (#2243, #2317, #2298).
- **RF, stability and circuit checks.** Handle floating charge in frozen stability sweeps, refine loop injections and evaluate margin sensitivities at refined crossings (#2241, #2343, #2246). Treat gaps near DC as missing data in n-port causality checks and separate resistor and load losses in PRIMA (#2254, #2303). Check controlled ports, series voltage balance and snapshot settling, and report wire thermal runaway alongside electromigration checks (#2325, #2342, #1998, #2322, #2326).
- **Sensitivity and netlists.** Reuse sensitivity columns during replay, identify unsupported delays by element, and handle foundry diode parameters and BJT model fields in adjoints (#2356, #2321, #2306, #2341). Correct controlled-source gain edits, BSIM4 tunnelling parameters and passive pin parsing (#2263, #2324, #2384). Keep transient startup options separate from declared DC sweeps, preserve charge during measurement and Fourier replay, and bind Spectre current saves to the requested terminal (#2315, #2332, #2311).
- **Waveforms, scripts and studies.** Preserve operating points, expression vectors and noise units during RAW round trips. Older ZWF readers reject files carrying the new noise flags (#2299). Keep measurement names literal and capture implicit AC device queries in control plots (#2304, #2305). Correct Monte Carlo resume checks, fork edits, indexed sweep grading, cold operating-point studies and `alterparam temp` binding (#2300, #2301, #2302, #2330, #2336).
- **Co-simulation.** Selecting `--digital-backend verilator` now prints one deprecation warning to stderr. The backend remains available, with retirement planned for v0.83.0 subject to qualification. FST tests build the vendored GTKWave `fstapi.c` reader independently of Verilator. See `THIRD_PARTY_NOTICES.md` for attribution.

## [0.81.1] - 2027-01-01

### 25 S0 correctness fixes

- **Device selection.** Map each netlist card to its assembled device for trial edits, mismatch and sensitivity calculations (#2368, #2369). G-INV-2 checks that reordering or renaming cards preserves each device’s results.
- **Models and currents.** Report MOS terminal currents as positive into each physical pin (#2310). G-INV-3 checks drain orientation and current balance on each device. Reject overrides of parameters that determine compiled Verilog-A loop bounds (#2364). Track PSP103 induced gate noise at the instantaneous bias and use the same transfer function for the residual and Jacobian (#2370).
- **Netlists and sweeps.** Apply scalar temperature overrides to DC axes and study corners (#2262). Preserve qualified metal layer names in SPEF and DSPF comments (#2281). Respect case-insensitive Spectre lookup while preserving numeric scales (#2360). Count SPICE pins before trimming dollar comments (#2385). Honor the mismatch switch in nominal `AGAUSS` expressions (#2335). Sweep scaled inline sources through the instance DC parameter (#2393).
- **Measurements.** Evaluate AC `PAR` arithmetic on complex phasors (#2313) and preserve the sign of live `pwr` expressions in measurements and quoted `WHEN` levels (#2363). Scoped G-INV-4 checks cover override propagation and equivalent probe expressions.
- **Control scripts and waveforms.** Read `nfreqs` and `rawfile` when commands execute (#2362). Keep both nested DC axes in projected tables (#2390) and differentiate each inner sweep separately (#2394). Preserve global assignments after `foreach` exits (#2395).
- **Transient integration.** Damp alternating trapezoidal currents on settled voltage-controlled voltage source loads (#2312). Refine diode and transistor reverse-recovery peaks (#2314). Bracket PWM current transitions and resolve smooth switch bands (#2367). Restart Gear at second order across held noise samples (#2371).
- **RF and reporting.** Evaluate PLL oscillator shooting noise at each offset (#2365). Report the lowest frozen gain margin with its phase crossing (#2366). Include the charge behind each published macro input capacitance (#2334) and flag incomplete flight records after write or flush failures (#2338).

## [0.81.0] - 2027-01-01

### Solver and sensitivity

- F1 shares deterministic device and DAE assembly and reuses sparse factors for supported DC, mismatch and AC adjoints.
- F2 certifies column dominance before reusing LU columns in DC pencil probes. F3 shares supernode scatter destinations in HELIX Newton refactors and preserves pivot checks.

### Veryl migration

- `--veryl` defaults to Celox 0.19.0. The legacy `tools/zams-cosim-veryl` runner is retired. Celox now runs 24 ported Veryl RTL, SAR and runner tests.
- `celox-cosim --observe` rejects unindexed instance-array paths before sampling. See the [release notes](docs/release-notes/v0.81.0.md) for migration instructions.

### 44 S0 correctness fixes

- **Netlists and controls.** Infer the dialect from active cards across nested includes and preserve SPICE ground names (#2164, #2190). Keep Spectre measurements out of the analysis schedule (#2166). Replace model aliases in `altermod` (#2169), expand lists in `foreach` (#2175) and use nominal Gaussian parameters outside HSPICE trials (#2189). Apply positional solver flags within the deck schedule (#2197) and reject ambiguous passive ratings before scaling (#2198).
- **DC operating points and sweeps.** Check each live block for singularity even at zero bias (#2179, #2180). Bound current imbalance by local voltage tolerance (#2181). Reapply nodesets at each inner sweep start (#2193) and release held hints before restarting feedback blocks (#2239). Seed singular loads through conducting junctions (#2213). Track feedback stages independently through folds and distinguish bias changes from branch jumps (#2192, #2240).
- **Device quantities and sensitivities.** Read resistor parameters in nominal card units (#2170). Include passive temperature slopes in aging derivatives (#2177). Combine OSDI defaults with enclosing instance multipliers (#2178) and scale native MOS quantities by copy count (#2185). Report RF, RPC, switched-capacitor and analog sensitivities in card units, including multiplied sources and switches (#2195, #2196).
- **Terminal currents and charge.** Align transient MOS1 probe signs with bias results (#2167). Expose diode, BJT and JFET bias currents and keep P-channel JFET currents positive into each physical pin in both analyses (#2204). Report BSIM4 gate overlaps across gate resistance modes (#2183). Project MOS1 Meyer charge through ideal steps (#2184) and retain gate charge derivatives in LDO and DAC metrics (#2187). Exclude independent diode sidewalls from breakdown (#2194).
- **Transient waveforms.** Integrate supply work with the trapezoidal restart current (#2162). Include adjacent print samples at decimal window boundaries (#2163). Damp alternating rates after behavioral `ddt` transitions (#2165), recover plate currents from the active charge matrix (#2171) and refine LC extrema before applying damping (#2214).
- **RF and extraction.** Check driven shooting phase noise on a finer mesh (#2182). Use each input’s delay for pole-free N-port launches (#2188) and retry oscillator startup at coupled tank terminals in Monte Carlo runs (#2212). Bind omitted-net coupling taps to host terminals per alter case (#2191) and recognize all positional RLGC line terminals in ERC (#2218).
- **Digital co-simulation.** Use Celox for Veryl two-state initialization and X/Z conversion (#2168), signed arithmetic under unsigned casts (#2172) and division of packed structure fields (#2173). Respect block-local nets in bidirectional drivers (#2174). Bracket fractional analog-to-digital crossings on the adaptive mesh (#2176) and suppress false edges during rail collapse (#2186).

### Follow-up

Pre-existing open issues in the range #2241–#2400 are tracked for v0.81.1.

## [0.80.0] - 2027-01-01

### Digital co-simulation

- Zams requires Xezim 0.12.0 or later for the Xezim backend and checks four RTL results before use. `HdlProject` resolves input bindings and supports VHDL dependencies under a SystemVerilog top with Xezim.
- CKP5 binds settled checkpoints to the HDL project, backend and resolved inputs. A typed `PortSchema` validates signal paths. Read-only VPI callbacks record settled DUT signals with `--observe`.

### Device models and solver

- Extended native SKY130 BSIM4 support for 1.8 V and 5 V devices. Added IHP SG13G2 parity checks for OSDI 0.4 and rejected ambiguous model providers.
- Kept unrelated BSIM4 SIMD lanes separate in the sparse Jacobian and closed insulated gate-only nets by charge. Aligned cold PTC recovery for large built-in BSIM4 circuits with OSDI, refined PTC solves and applied a charge roundoff floor to the first UIC step.
- Added opt-in `--allow-negative-cap-clamp` for small negative extracted capacitors. Solver policy and checkpoint hashes distinguish the clamp bound and affected cards.
- `dc_root` reuses sparse ordering across matching DC pencil probes and uses approximate minimum degree (AMD) ordering to defer wide capacitance hubs during elimination.
- Driven harmonic balance now rejects `method` and `trannoise_fmax` without a companion `.tran` analysis.

### Provenance and deterministic verification

- The CLI reports tracked Git changes in `--version` and JSON provenance. The offline cold-start sandbox replays the shipped help and checks circuit results from an empty home.
- Added directional Jacobian finite-difference checks, the RPM metamorphic matrix, 16 degenerate topologies, an 84-cell option matrix, a historical S0 effectiveness gate and analytic Monte Carlo equivalence tests (TOST).
- V2-1 groups 127 integration targets into 70 opt-in test binaries. CI runs `zams-detmath` on ARM64 Linux and macOS.

## v0.79.0 (2027-01-01)

- Native device equations, noise calculations and adaptive step control now use shared binary64 math kernels. Rounding changes can affect transient step sizes and trajectory hashes.
- On Linux, the CLI clears `LD_PRELOAD` for child tools. The strict OSDI audit checks PSP103 bindings and requires both PSP103 and BSIM4 ECL models.
- Added bit-for-bit comparisons of transient histories across 1, 4, 8 and 20 workers.

## [0.78.0] - 2027-01-01

### Clients and Builds
- Retired the `libzams` build and the `ZAMS_LIB` startup variable. Use the [CLI from C or Python](docs/integrations.md#running-from-c-or-python) or supply an external ABI 2 library for the [legacy clients](tools/zams-capi/README.md).
- Removed the `embedded` and `verify-driver-breaks` Cargo features. Moved session and snapshot regressions into the CLI test suite and updated co-simulation scripts to use the Rev. 3.1 digital backend options.

### Solver and Waveforms
- Moved Schur solvers into the circuit module and added regression checks that compare results with and without profiling.
- Renamed the Rust waveform module from `zams_cli::xwf2` to `zams_cli::zwf` while preserving the `.zwf` file format.

### Solver and Checkpoints
- Made modified nodal analysis (MNA) assembly independent of device declaration order with `SlotMap`. Electrical rule checks retain source locations in declaration order.
- Restored the original device order for validated source-order checkpoints and rebound built-in and OSDI drain-current probes without relaxing `SOLVPOL2` checks.
- Refined high-gain loop probes and made switched frequency-response retries use the same time grid for both amplitudes.

### Offline Startup and Monte Carlo Studies
- Added cold and warm startup checks for built-in BSIM4 with 1, 4 and 8 threads. The Linux runner blocks network access and uses an absolute `TMPDIR` across directory changes.
- Added 10,000 seeded, correlated Monte Carlo trials to check statistical equivalence, tail quantiles and deterministic results across worker counts and shard merges.
- Restricted campaign-wide missing-descriptor errors to the primary diagnostic so numerical initialization failures affect only the individual trial.

### Release Verification and CI
- CI checks the archived CLI’s commit and compares divider digests across four platforms. Publishing now requires promotion of a verified dry run.

For public benchmarks, see `oss-spice-bench` via [docs/benchmarks.md](docs/benchmarks.md).

## [0.77.1] - 2027-01-01

### Fixed
- Container builds now use the release commit SHA when Git cannot read the checkout. This restores the build identity required for `zams check --erc` to report `PASS`.
- The release workflow checks that each archived CLI reports the expected commit in `zams.result/3` on Linux, macOS and Windows.

See [docs/benchmarks.md](docs/benchmarks.md) for public benchmarks in `oss-spice-bench`.

## [0.77.0] - 2027-01-01

### Breaking CLI and Contract Changes (Rev. 3.1)
- Cut over transient presets to the canonical 4-preset ladder (`cx` default, `ax`, `mx`, `vx`) and the Expert-4 option surface; retired legacy flags, aliases, `ngspice` argv[0] personality, and unlisted `ZAMS_*` environment variables now fail closed (exit 2) with migration hints and emit a single `zams.result/3` `ERROR`/`INCOMPLETE` document under `--json`.
- Replaced `zams.result/2` with `zams.result/3` carrying observed `SOLVPOL2` policy digests (`solvpol2_sha256`), `topology_digest`, `artifact_digest`, `permanent_shunt_siemens`, `determinism` (`thread_count`, `trajectory_hash`, `fp_control_word_ok`), and causal `rules_lock` verification.
- Bound `SOLVPOL2` digests into analog checkpoints, prefix caches, and campaign resume manifests; legacy checkpoints and stale resumes are rejected with exit 3.
- Default `--threads` (including `check --erc`) and study `--jobs` are now serial (`1`) unless explicitly requested; `--probe` and `.save` in transients no longer alter the initial charge law.

### Added and Improved
- Extracted deterministic sparse linear algebra (`Csc`, sparse LU, ordering, and scalar oracle selection) into the new workspace crate `zams-lin` with zero-ULP parity across worker counts.
- Added coupled insulated-gate DC charge-and-channel closure (`0.0 S` permanent artificial nodal shunt, excluding non-quasi-static BSIM3/4 gates) and damped Gmin / bistable feedback-pair handling for floating extracted PEX inputs.
- Resolved all remaining P2 compatibility and analysis issues (`#1506`, `#1507`, `#1513`, `#1521`, `#1528`, `#1530`, `#1532`, `#1537`, `#1538`): positional BJT/JFET `alter` areas, `altermod` parameter aliases, nested Spectre `dc param=` sweeps, `.control` `.step` multi-analysis `meas` plots, `check scope` transient startup views, `compat` mismatch/noise sensitivity device reporting, case-sensitive study island overrides, scoped SPICE `.func`/nominal `agauss` expansion, and lazy Spectre `?:` branch evaluation.
- Added opt-in Rule B parallel T3 overlap (`ZAMS_PARALLEL_T3=1`), separated public cross-simulator benchmarks to `oss-spice-bench` (`docs/benchmarks.md`), and added the strict real-silicon Open-PDK replay harness (`scripts/dev/replay_scoreboard.py` and `scripts/dev/verify_replay.py`).
- Unified TR-BDF2 adjoint history weights across terminal, checkpoint, and cell sensitivities while preserving established moving-step rounding.

## v0.76.0 (2026-12-31)

This P0/P1 correctness sweep covers solver startup, model evaluation and analysis results. See the [release notes](.github/release-notes/v0.76.0.md) for changes that can affect existing decks.

- **Checks.** Plain `zams sim` reports `.soa` violations as advisory (`"binding": false`) only when a mandatory check such as `.assert` triggers evaluation. Pass `--soa` to run the checks explicitly and make violations binding (exit 1). Strict checks now include the zero-time row in `csv_sha256` whenever the reference contains it. Update pinned digests for those checks.
- **Solver.** Conserve charge through controlled voltage outputs at UIC startup, retain derivative feedback and account for winding flux across series elements. Bracket switched behavioral voltages at predicate crossings.
- **OSDI and PDKs.** Replay BSIM4 gate limiter inputs, check temperature response between audit corners and reject event-latched state in forced shooting.
- **RF, HB and PSS.** Carry termination noise through periodic analyses, separate the IQ carrier from the harmonic balance bias and land switch crossings at coincident source corners.
- **Sensitivity and mismatch.** Support final branch currents in transient derivatives, reject moving voltage steps in transient adjoints and differentiate Spectre controlled-source gains in DC and transient mismatch.
- **Co-simulation.** Sample device currents on committed steps. Preserve reset conditions and expression widths in Veryl and bind integer arguments to Celox `$itor` calls.
- **Control output.** Route RAW and `wrdata` exports to the selected analysis and noise plot. Use rebuilt DC curves for gm/Id tables.
- **Verification.** The F0 state-replay verifier checks flow and charge Jacobians per residual row. Rev 3.0 workspace checks enforce dependency pins, package boundaries and test migration records.

## [0.75.0] - 2026-12-31

See the [release notes](.github/release-notes/v0.75.0.md) for restart and campaign guidance.

- **G1.** The new `zams-pattern` leaf crate handles sparse matrix structure, slot maps and block ordering for `zams-solve`.
- **D5+D2.** Check native device Jacobians across DC, AC and temperature. `--noise-fmin` sets the transient flicker band independently of stop time. Sampled spectral density error was `<= 0.25%` (measured worst case `0.2265%`) for tested non-pink `e in {0.6, 0.8, 1.2, 1.7}` over `10 kHz..25 MHz` and `<= 0.7%` for pink `e=1.0` over `100 kHz..4 MHz`.
- **D1.** Tracked terminal currents include displacement current via `I_k = F_k + D_n Q_k`. The optional `PROBQDT1` checkpoint record preserves accepted history.
- **S3a.** `--forensics-out` writes failure forensics JSON. `--checkpoint-on-failure` saves the last accepted transient state when available.
- **B-Shard.** `campaign --shard K/M` partitions PVT cases. `--merge-shards` checks coverage and replays trials in serial order.
- **Q3-Hygiene.** Verify BSIM4 header provenance with `cc -M`, enforce the release archive `.osdi` denylist and update REUSE attribution.
- **Velocity Phase 3 (L3).** Promote a successful release dry run after verifying artifact digests, file inventories and the target tag.

## [0.74.0] - 2026-12-31

See the [release notes](.github/release-notes/v0.74.0.md) for model validation and checkpoint compatibility.

- **OpenRAM hierarchy.** Reuse deterministic subcircuit scopes and MOS prototypes while preserving each instance’s pins and local model names.
- **SKY130 memory use.** Share repeated model operands and specialize nominal mismatch wrappers. Nested overrides and random draws stay private. Nominal `AGAUSS` now requires nonnegative absolute variation and a positive sigma count.
- **Transient ringing.** Refine suspected trapezoidal oscillations with half steps to protect high-Q tanks and resolved magnetic transients.
- **DC and RC performance.** Try audited cold pseudo-transient continuation (PTC) before static retries on eligible singular large MOS systems. Screen grounded RC reversals against voltage and charge error.
- **Source charge (R2.17).** Track charge delivered on accepted steps across five integration methods without adding matrix rows. Checkpoint writers can opt in to saving charge history.
- **Release tooling.** Package reproducible Opus audits, rebalance Linux and Windows test jobs and require a complete Windows Full run for release.

## [0.73.0] - 2026-12-31

See the [release notes](.github/release-notes/v0.73.0.md) for resistor geometry and startup changes.

- **SPICE and HSPICE (Wave A).** Bind bare and quoted numeric `.model` expressions, including the `res_generic_po` example on line 134 of SKY130’s `sky130_fd_pr__model__r+c.model.spice`. Apply sheet-resistor offsets at both edges by default.
- **Floating nodes (Wave B, Arch-D).** Initialize eligible unobserved RC islands by conserving charge in transients and positive-frequency AC. Use `--strict-dc-float` to require a conductive reference.
- **BSIM3v3.2 (Wave C).** Preserve patch selection, bind bin parameters in the declaring scope and handle unique sub-nanometre bin gaps at SKY130 device boundaries.
- **Clean DC (D0 and F1).** Project active voltage constraints when checking DC roots. Select winding chords from the remaining voltage laws when a current hold breaks a three-inductor loop.
- **Transient steps (`vx_tmax`).** Honor an explicit `.tran` TMAX as a hard ceiling in the `vx` preset.
- **DC recovery (D1-PTC).** Use pseudo-transient continuation with zero artificial shunt conductance. Retain physical leakage and enforce charge closure on passive floating components.
- **OSDI (M1).** Intern identical ordered instance inputs and isolate edits on write.
- **UIC (U1).** Use a two-stage affine projection to initialize charge and recover branch currents under voltage constraints.

## [0.72.0] - 2026-12-31

The 13 Group B waves improve sweep execution, co-simulation and measurements. See the [release notes](.github/release-notes/v0.72.0.md) for migration examples.

**Spectre compatibility.** Omit `start` on `tran` or specify a literal zero. Replace `start=tstart` with `start=0` even when `tstart` evaluates to zero. Use `outputstart` to delay samples while integrating from zero.

- **Control programs.** Apply edits after case selection, bind Spectre guards per analysis, share plot numbering and preserve earlier text and RAW outputs. Refs #1386, #1387, #1388, #1389, #1390, #1391.
- **Deck evaluation.** Expand grouped terminals, repeat alternate analyses and distinguish a stepped `temp` parameter from operating temperature. Honor angle units, reject nonfinite intermediate values and parse RPC deck comments consistently. Refs #1395, #1397, #1409, #1414, #1415, #1419.
- **Co-simulation timing.** Retain delivered receiver levels across feedback and preserve ramp timing, short integration intervals and interior extrema in projected measurements. Refs #1372, #1373, #1374, #1376, #1431, #1434.
- **Control measurements.** Evaluate probes and Fourier components on each stored transient. Respect amplifier options, signed exponents, extracted paths and supply variables. Refs #1420, #1429, #1433, #1454, #1460, #1461.
- **Sensitivity.** Account for inherited resistance, device parameters, UIC and source corners. Continue mismatch runs along rebuilt DC curves and reject unstable slopes. Refs #1362, #1364, #1382, #1427, #1446, #1448.
- **Analog startup.** Bias eligible open-loop logic outputs at DC, match named returns and preserve voltage and derivative limits at steps and delays. Refs #1435, #1436, #1437, #1438, #1525, #1554.
- **Mismatch and timing.** Distinguish crossings from tangencies, retain inductive voltage jumps and switch landings, and report file-source and per-copy resistance sensitivities. Refs #1449, #1612, #1668, #1692, #1744.
- **SPICE dialects.** Preserve source waveforms during AC and DC edits, read past included `.end` cards, diagnose ambiguous syntax and bind HSPICE ground and LTspice global supplies. Refs #1462, #1464, #1465, #1466, #1467, #1469.
- **Extraction and HDL.** Retain DSPF probe taps and shunts, check MOS finger parameters, inherit library selections and honor connection resistances. Preserve RC slope events on replay and size inverted reductions to one bit in Celox. Refs #1407, #1489, #1585, #1662, #1691, #1696, #1792.
- **Spectre scheduling.** Order conditional sweeps and alters, scope local options and passive models, and apply pulse and PRBS edge defaults. Refs #1396, #1398, #1399, #1471, #1473, #1474.
- **Sweep plots.** Restore default units, apply vector and scale changes to selected plots, expand output arguments per point and retain element edits and capacitor geometry scaling. Refs #1476, #1477, #1478, #1479, #1481, #1482.
- **Mixed decks.** Center PAT transitions on bit boundaries, retain resistor noise metadata, track escaped Spectre names and delimiters, protect inputs from report writes and include rounded DC window endpoints. Refs #1483, #1490, #1491, #1559, #1561, #1563.
- **Sessions and analysis.** Rebuild edited sweep grids, separate include caches by parser mode and split expanded `foreach` lists at top-level commas. Measure PAM4 rail spacing at symbol centers and include vertical steps at rounded transient limits. Refs #1636, #1686, #1699, #1708, #1715.

## [0.71.0] (2026-12-31)

The seven Group A waves improve transient accuracy, device measurements and RF analyses. See the [release notes](.github/release-notes/v0.71.0.md) for changes to startup currents and noise results.

- **DC and startup.** Preserve weak returns behind low-resistance leads, sum parallel winding currents under UIC, conserve impulse charge through current controls and derivative rows, and start sampled and crossing noise from the declared state. Refs #1487, #1509, #1455, #1456.
- **Adaptive transients.** Check Trap restarts with nonlinear charge, winding flux and rate reversals. Resolve slow transformer ramps, Gear output curvature, branch and supply currents, behavioral time comparisons, repeating PWL resets and delay arrivals. Refs #1442, #1444, #1424, #1425, #1586, #1596, #1439, #1452, #1697.
- **Models and hierarchy.** Scope inline Spectre primaries and binned model edits. Use the conducting MOS1 terminal for BTI, replay private-terminal bias, initialize StrongARM tail sensitivities, calibrate diode breakdown across temperature and measure IBIS crossings before resampling. Reject unsupported global shunts. Refs #1416, #1470, #1426, #1710, #1548, #1602, #1488, #1369.
- **OSDI and operating points.** Use the solved analysis for saved variables and noise mode for noise transfer. Preserve coupled jump equations, resolve static ramp samples and exclude nonlinear flow inputs from voltage-based reuse. Count device copies once, scale PSP103 outputs, normalize BSIM6 PMOS thresholds and pair intrinsic transconductance with input charge for fT. Refs #1432, #1423, #1458, #1707, #1441, #1497, #1717, #1498, #1709.
- **Transfer and passive networks.** Follow Spectre sweep and alter grids in XF, refine STB crossing brackets and check FFT harmonics against dense samples. Scale mismatched RLGC lines, check reflected voltage and current in passive fits and limit steps at switched edges. Refs #1410, #1383, #1413, #1453, #1508, #1472.
- **RF and noise.** Carry port phasors into PAC, reject unresolved mixer conversion and unsupported passive noise sensitivities, and honor port temperature and resistor noise length. Match thermal modes to the timing adjoint and account for offset-dependent bias response in phase noise. Refs #1486, #1689, #1366, #1626, #1718, #1690, #1720, #1722.

## 0.70.0 (2026-12-31)

Zams tightens verification and isolates co-simulation runner builds. See the [release notes](.github/release-notes/v0.70.0.md) for checks that can now reject a previously passing result.

- **Verification Rigor & Oracle Honesty.** The 12 P0 waves remove false passes in ERC, LTI and STB analyses, transient simulation, BSIM4 comparisons and EMIR. Studies and campaigns check their inputs before reusing results. Co-simulation preserves unresolved logic, the control VM checks for disagreement across sweep plots and waveform comparisons require the expected units.
- **Clean-Room Release Pipeline.** The release workflow splits CLI, Veryl and Celox builds across 10 jobs. It verifies both runners’ checksums and provenance before packaging `cosim-runners` and checks the exact set of seven release archives and their checksums.

## 0.69.0 (2026-12-31)

Zams ships 35+ bug fixes and changes how it loads local startup files. See the [release notes](.github/release-notes/v0.69.0.md) for upgrade guidance.

- **SPICE and Spectre.** Treat dot-prefixed SPICE titles as text, recognize control block terminators across readers, accept bare LTRA flags and preserve scale suffixes on noise sweep bounds.
- **Device models and analyses.** Check BSIM4 parameters after geometry binning, preserve signed terminal currents and correct MOS threshold and multiplier handling in mismatch and AC analyses. Fix noise calculations and transient limit checks.
- **RF and multiport networks.** Refine oscillator phase noise in harmonic balance (HB) and periodic steady state (PSS), check periodic STB decay against forced PSS stability and interpolate delayed nport launches per input before filtering.
- **Startup and diagnostics.** Select local startup files with `--spiceinit PATH`. Zams checks OSDI paths and loads verified private copies. Opt-in ERC checks detect disconnected ports and isolated extracted fragments. Co-simulation reports changing pins and recent logic values when available.
- **Testing and portability.** Deduplicate CLI tests, rebalance the five CLI shards and separate Windows Full CI solver tests by compile mode into three shards (`K=3`). Centralize Windows path canonicalization and pin LF endings for sources, netlists and fixtures.

## 0.68.1 (2026-12-30)

Patch release superseding the unpublished v0.68.0 tag so `scripts/check_docs.sh` G8 ignores inline shell comments in the root `README.md` quickstart block (`./zams demo`). Ships the refreshed paired AWS EC2 `c8a.2xlarge` v0.67.0 benchmarks and 32-line release-invariant `README.md` with zero solver changes under `crates/`. See the [release notes](.github/release-notes/v0.68.1.md) for details.

- **Release check fix:** Strip inline `#` shell comments via `shlex.split(..., comments=True)` when `scripts/check_docs.sh` G8 executes the root `README.md` quickstart command.

## 0.68.0 (2026-12-30)

Refreshes the official AWS EC2 `c8a.2xlarge` SKY130 11-bit SAR ADC benchmarks against freshly paired ngspice-47 KLU runs using the published v0.67.0 binary, and simplifies the root `README.md` into a release-invariant doorway. No solver code changed. See the [release notes](.github/release-notes/v0.68.0.md) for details.

- **Benchmarks.** On Full-RC and C-only extractions, `ax` and `mx` reproduced all five ADC codes and matched at 1 and 8 threads (0 ULP). Archived v0.42.0 under `aws_sar_adc_v0420` and `docs/benchmarks-history.md`.
- **Documentation:** Replaced the root `README.md` with a 32-line release-invariant doorway (no version pins or front-page benchmark tables) and updated `docs/roadmap.md`.

## 0.67.0 (2026-12-30)

Zams adds bitwise-identical sparse solver and static-Newton optimizations, analytical verification checks, over 90 bug fixes across netlists, RF, co-simulation and signoff workflows, and a redesigned README and documentation index. See the [release notes](.github/release-notes/v0.67.0.md) for details.

- **Solver hot paths (0-ULP):** Packed CSC/CSR residual and subtraction loops, branch-local sparse LU subtree offsets, two-level Helix panel scheduling, reached-row passive LDL gathers, Schur worker-budget sharing, precomputed LDL update ranges, cached CSR diagonal positions, and static-Newton OSDI charge-Jacobian skips.
- **Analytical and model checks:** Added Stuart–Landau PPV and white timing diffusion verification, dense DAE monodromy cross-checks, I2C clock-stretching checkpoint replay, and MOS1 Meyer `Cgg` / SG13G2 PSP103 AC current-gain parity checks.
- **Netlists, RF, co-simulation and signoff fixes:** Resolved edge cases across SPICE/Spectre corner and parameter scoping, HB/PSS/shooting/nport/noise analyses, Xezim/Icarus/Veryl co-simulation and study resume, STA/SPEF/SI/EMIR workflows, and yield/sensitivity adjoints.
- **Documentation:** Replaced the root README with a 3-line standalone Quickstart and accuracy-paired benchmark table, moved the full guide index to `docs/README.md`, and removed `llms.txt`.

## 0.66.0 (2026-12-30)

Zams adds three checks for contributors preparing changes to the workspace. See the [release notes](.github/release-notes/v0.66.0.md) for the scope of each check.

- `scripts/check_baseline_manifest.py` checks the manifest records used for accuracy and phase-timing comparisons.
- `scripts/check_workspace_dag.py` checks workspace dependencies against the allowed package boundaries, along with external pins and restricted Rust constructs.
- `scripts/check_test_migration_ledger.py` compares Rust tests against a Git base and reports tests that were dropped or changed during a move.

## 0.65.0 (2026-12-30)

Sparse direct solver updates for extracted circuits. See the [release notes](.github/release-notes/v0.65.0.md) for verification guidance.

- Fuse four-column supernode updates in cached sparse LU panels during refactorization. (`021d18deeb32`)
- Accelerate flat sparse LU triangular solves and unit-scaled schedules with compact residual-slot indexing. (`50be54b97a0b`)

## 0.64.0 (2026-12-30)

Zams unifies model-engine selection across open foundry kits, verifies BSIM3 revisions before simulation and expands IHP SG13G2, SG13CMOS5L, OpenSUSI TR-1um and extracted SPICE support. See the [release notes](.github/release-notes/v0.64.0.md) for supported cards, kit installation and upgrade guidance.

- **BSIM3 & model qualification.** Unified revision selection across PDK discovery and OSDI setup. Added an offline builder for the Berkeley 3.2.4 and 3.3.0 models and comparisons with ngspice-47 for DC, CV, AC, transient and noise. Refined the charge derivative check near zero body bias on TR-1um MNE devices while requiring two resolved probes to agree on the entire column.
- **PDK registry & OpenSUSI TR-1um.** Shared kit definitions across installation and diagnostics. Added local SKY130B, GF180MCU-D and WaferSpace profiles, support for the IHP checkout layout, pinned OpenSUSI TR-1um IP62 cards with both BSIM3 engines on one receipt and an explicit `pdk build bsim3` command for trusted builders.
- **IHP SG13CMOS5L & SG13G2.** Verified SG13CMOS5L cards separately from SG13G2 while sharing the PSP103 engine. Corrected VBIC routing and thermal connections and expanded RF checks for SG13G2.
- **SPICE & extracted netlists.** Preserved quotes and paths across continued cards, checked nested subcircuit names, resolved instance arguments in the caller’s scope, preserved indexed taps and embedded dollar signs from kpex, resolved continued library paths before lookup and bound constant and linear terms on `POLY` sources.
- **Solvers & built-in BSIM4.** Bounded harmonic balance roundoff at grounded internal contacts, allowed a full Newton solve when removing a weak DC shunt from a CMOS stack, gathered voltages directly into built-in BSIM4 device tiles when limiting is off, cleared sparse Jacobian entries by index and flagged new or expanded Rust target features in the invariant check.

## 0.63.0 (2026-12-30)

This release corrects how Zams handles switching edges, periodic stability and mixed-language sweeps. See the [release notes](.github/release-notes/v0.63.0.md) for examples and upgrade guidance.

- **Transients and OSDI.** Preserved diode charge and current balance through switching, honored fixed-clock time grids, scaled `ddt` error limits by derivative gain and propagated fatal OSDI messages even when a model omitted the error flag.
- **RF and noise.** Preserved voltage and current constraints in harmonic balance, refined PSS and Floquet stability checks and included MOS1 series losses and body effect in noise sensitivities.
- **Circuit checks.** Corrected STA supply mapping and clock alignment, based high-impedance ERC on equivalent DC conductance, checked Liberty switching energy at the end of each window and retained short gaps in EMIR runs.
- **Sizing and trim.** `opt --sigma` compares limits by distance to their nearest failure points. SQP retries retain better feasible designs. TCXO trim counts distinct temperatures before fitting.
- **SPICE and Spectre.** Mixed decks resolve sweep targets after evaluating guards, distinguish a SPICE parameter named `temp` from operating temperature and apply `.control` settings in command order.
- **Co-simulation and Windows.** Corrected VAMS initialization, Celox real-valued muxes, non-overlap checks at 0 V startup and non-ANSI port widths. Made the `ax` diode regression portable and fixed Windows Clippy warnings.

**Noise replay.** Zams now distinguishes the seed from the source identifier when generating transient white noise. Regenerate reference waveforms even if you reuse the same seed.

**Co-simulation compatibility.** With `vsup=auto`, a pin whose explicit rail conflicts with the only unscoped domain in its island now reports “no compatible domain”. An unscoped numeric supply and a named rail can also make automatic selection ambiguous. Select the domain by name or specify both `vdd` and `vss` on the pin.

**Checkpoint compatibility.** Zams rejects older checkpoints that contain crossings with expression thresholds or differential triggers. Restart those simulations from the beginning to rebuild the crossing counts.

**Waveform event output.** `wave query --events` now prints decimal values for `a2d_real` and `d2a_real` rows in CSV and JSON. Update readers that expect hexadecimal words. The event files still store the original bits.

## 0.62.0 (2026-12-29)

This release hardens transient, periodic, harmonic balance, loop-gain and mixed-signal cosimulation accuracy across edge cases while keeping 0-ULP thread determinism, and streamlines the human README and AI documentation entry point. See the [release notes](.github/release-notes/v0.62.0.md) for solver changes and verification details.

- **Transient and transmission lines.** Preserved switch steps across cascaded and lossy `T`/`W`/`O` lines with mid-echo checkpoint parity, resolved smooth delayed waves in adaptive Trap and Gear, enforced ideal transformer voltage ratios, preserved diode anode lead currents during turnoff and smoothed the MOS1 reverse clamp.
- **RF, harmonic balance and loop gain.** Fixed driven HB open-resistor constraints, absolute row tolerances and ideal supply rails; aligned forced PSS periods and fast ringing Floquet checks; and separated parallel MOS gates from Miller feedback in `stb --loops`.
- **Monte Carlo, DC and OSDI.** Preserved `.nodeset` bias through built-in BSIM4 DC limiting, replayed SPICE hierarchy draws per Spectre Monte Carlo trial, bisected accepted transient steps for noise verification and refined OSDI Jacobian probes for small physical units.
- **Mixed-signal cosimulation and docs.** Kept uniform cosim samples bit-exact across idle wakeups, accepted zero-based packed typedefs on host inputs, checkpointed VAMS instance RNGs with ordered `$strobe` output, and streamlined `README.md` and `llms.txt`.

## 0.61.0 (2026-12-28)

This release speeds up sparse LU, cold DC recovery and OSDI device assembly on large extracted circuits while adding a deterministic 3D RC+CC PEX benchmark harness. See the [release notes](.github/release-notes/v0.61.0.md) for solver changes and limits.

- **Sparse LU and PEX.** Blocked HELIX panel updates across narrow elimination levels, parallel packed PEX value gather, overlapped sparse solve checks and faster symbolic reach keep 0-ULP agreement across thread counts.
- **OSDI and MOS1.** Exact BSIM4 channel results reuse across matched fingers, disjoint OSDI scatter fuses into fewer passes and MOS1 restores depletion tangents while screening charge-free OSDI returns.
- **DC and AC solvers.** Cold DC Newton reuses the cold factor during Gmin stepping, detects clamped leakage crawls and dedicates the full thread budget to large recovery steps. Recycled AC sweeps count certified reuse and bound failed Arnoldi work per band.
- **Benchmarks.** Added `scripts/bench_3d_rc_cc_pex.py` with a deterministic 3D RC+CC mesh and MOS-dense inverter preset for paired timing and bitwise checks.

## 0.60.0 (2026-12-28)

This release adds loop-gain budgets for extracted circuits and bounds replay for terminal voltage sensitivities. See the [release notes](.github/release-notes/v0.60.0.md) for examples and solver changes.

- **Parasitics.** `zams why pex --budget` ranks DSPF and SPEF segments and nets by their effect on the Tian return ratio at one frequency. Use `--lyrdb` to see the ranked segments in KLayout.
- **Sensitivity and restart.** `sens --analysis tran` uses bounded replay by default on eligible circuits. Analog checkpoints now track prescribed derivatives and the outgoing slopes of sources.
- **DC, AC and RF.** The DC solver assembles independent blocks locally. Recycled AC sweeps use deterministic frequency bands. Pole-zero analysis preserves fast BJT transmission zeros. Harmonic balance and shooting preserve floating charge and winding flux.
- **Models and diagnostics.** Zams selects BSIM3 providers by revision, reports PSP103 pin currents in external terminal order and identifies conflicting transient noise settings by source location in `compat`.

## 0.59.0 (2026-12-28)

This release adds CPU-specific OSDI builds, solver profiling and sparse loop-gain sensitivities. The [release notes](.github/release-notes/v0.59.0.md) list all 98 tracked issues addressed across 17 P1/P2 batches.

- **OSDI builds and provenance (Path A).** Opt into a single-target BSIM4 OSDI build with `--march x86-64-v3` (`-O2 -march=x86-64-v3 -fno-fast-math -ffp-contract=off`). Paired Linux builds use runtime CPUID checks to fall back to `x86-64-v2`. `check_osdi_isa.py` verifies each ELF image. Results matched at 0 ULP (`1T == 8T`) within each of `cx`, `ax`, `mx` and `vx`.
- **Solver controls and observation.** `sim`, `op`, `dc` and `ac` accept typed `--batch-mode auto|solo` and `--profile-phase0 [PATH]` options. The signed v0.59–v0.62 hook ledger records behavior-neutral solver inspections. New checks audit OSDI and PDK provenance against the SBOM and keep `--moves` out of the crates.
- **Parasitics and adjoints (Proof #1a, S1).** `tian_solve` reuses one sparse factorization per frequency for loop gain, full-capacitance `∂T/∂ω` and RC wire adjoints. `WireEdges` identifies individual resistors and capacitors. A lazy `TransposeSolve` reuses the forward factors.
- **Extraction and mismatch.** DSPF and SPEF share a lexer. The PDK audit checks local mismatch scaling for SKY130 and IHP SG13G2. `DrawLedger` supports strict-key `base+shift` replay.
- **Compatibility and analysis.** Changes cover Spectre, SPICE and Verilog-A front ends, `.meas`, `.alter`, `.control`, `.step`, RAW/CSV/JSON output, EM/IR AMG, PWL, transmission lines and Laplace sources. RF work covers noise figure, load-pull, harmonic balance and pole-zero XF. Other corrections cover studies, Monte Carlo, optimization, `pyzams`, the C API, ERC, `why` and co-simulation.

## 0.58.1 (2026-12-28)

This release resolves 286 tracked issues across analyses, front ends, characterization, and cross-platform CI while preserving 0-ULP determinism. See the [release notes](.github/release-notes/v0.58.1.md) for details.

- **Stability and parity.** Resolved 286 tracked issues across DC, AC, transient, sensitivity, mismatch, harmonic balance, PSS/PNoise/STB, Monte Carlo, OSDI, Spectre/SPICE/Verilog-A front ends, EM/IR, cosimulation, characterization, and CLI workflows while preserving 0-ULP `1T == 4T` determinism across `cx`, `ax`, and `mx`.
- **Characterization.** Hardened sequential and combinational Liberty characterization (DFF grounded-load charge/energy windows, settling retries, MOS1 transmission-gate latches, and unloaded-drain regularization) with byte-identical 1T/4T OpenSTA-validated output.
- **Device and solver fixes.** Resolved tied-plate BSIM4 charge conservation, PSP103 Schur equilibration across temperature/bias, temperature-aware mismatch across DC/AC/transient, comparator-edge adaptive bracketing, and AC sensitivity convergence on switched-off BSIM4 devices with `rbodymod=1` / `tnoimod=1`.
- **Cross-platform CI.** Aligned cross-platform test assertions for Linux glibc 2.39 and Windows MSVC UCRT (`wcd_adjoint` tangent-saddle tolerance and `mx_adjoint` platform-guarded glibc digest with cross-platform worker/storage determinism).

## 0.58.0 (2026-12-27)

This release rolls up v0.45.0 through v0.58.0. See the [release notes](.github/release-notes/v0.58.0.md) for workloads, limits and examples.

- **Charge-conserving OSDI dormancy.** Opt in with `--preset vx`. On the [23.7k-node full-RC SKY130 SAR](docs/benchmarks-v0580-vx.json) with standard BSIM4 OSDI, `vx` and `mx` agreed on 5/5 codes. The maximum strobed difference was 11.8 µV and the worst crossing shift was **68.6 ps**, with zero changed edge sequences.
- **Other measured workloads.** Peak differences from `mx` were 12.2 nV on SG13G2 SRAM and 0.28 µV on SKY130 gated logic. With batch SIMD `bsim4_ecl_v40_bt_simd.osdi`, all five codes matched and the maximum strobed difference was 8.64 µV. Measured `vx` runs matched at 1, 4 and 8 threads (0 ULP). Legacy `cx`, `ax` and `mx` results matched their prior baselines (0 ULP).
- **Adjoint optimization.** `zams opt` adds `wcd`, `minimax-pvt`, `pareto` and `multifidelity` modes. `study sim --prune` screens PVT corners. `study center --adjoint` uses `NetlistGradientProvider` and reports fallback methods.
- **Signoff and characterization.** `zams why pex` compares `--old-spef` and `--new-spef` with SPEF `*C` coordinate provenance. `wave diff --align --ttol` checks adaptive traces and `sens --emit-ngspice` exports perturbation decks. `zams char` supports static CMOS `.subckt` inputs, multiple PDK corners and Monte Carlo audits of MOS1 LVF tables. Tests cover joint 2D setup/hold. The two-stage OpenSTA 3.1.0 check reported CCS driver `CONSUMED` and receiver `NOT_CONSUMED`.
- **RF and power.** AC sweeps can reuse factors and Krylov vectors. S-parameter and noise adjoints, two-tone QP-HB and the oscillator PPV adjoint extend RF analysis and phase-noise estimates. EM/IR adds AMG, LDLT and electrothermal sensitivities. New adjoints cover stability, eye metrics, PMICs, aging, saltation, switched capacitors, analog figures of merit, BJTs and OSDI devices.
- **Reduction, yield and repeatability.** Use PRIMA or POD-DEIM for model reduction, DWR for transient error estimates, AIS or SORM for rare failures and QMC or MLMC for means. Run six-sigma yield checks, fork campaigns or trees from checkpoints and certify deterministic replay with `zams cert`. `delta` verifies transient edits and `rpc --stdio` serves JSON-RPC sessions.
- **Sessions and builds.** `zams_session_clone`, `patch_param` and `verify_cold=True` support independent runs and 0-ULP checks. Python’s `ZamsSessionPool` guards against re-entry. All seven standalone research modules are opt-in through the `legacy-islands = []` feature of `zams-solve`. None enter the default CLI and no tests were removed.

## 0.44.0 (2026-12-27)

- **C and Python sessions.** The standalone [`libzams` C99 API and `pyzams` wrapper](tools/zams-capi/README.md) run OP, DC, transient and AC analyses in memory. Change parameters or temperature between runs and read results through zero-copy vector views.
- **Transient solver APIs.** Fork an accepted startup with copy-on-write snapshots or stop early when a watch reaches a final verdict. Delta-ECO uses Merkle hashes and waveform relaxation to reuse unchanged blocks. A two-stage Rosenbrock-W integrator handles stiff systems with constant mass matrices.
- **Sparse solves and devices.** The solver adds FP32 LU with FP64 iterative refinement, nested-dissection supernodal LU and Woodbury updates through rank 32. Flat device arrays support residual evaluation with or without the Jacobian. Subcircuits can share identical model data, and a reduced MOS model specializes 36 mode combinations.
- **Yield and memory.** Multi-fidelity Monte Carlo estimates means with control variates. Danskin gradients rank design parameters by reliability-index sensitivity. Tests cover eight-lane sampling, OpenRAM-style 6T dormancy and a synthetic SRAM failure estimate near 4σ checked against four million brute-force draws.
- **Power and interconnects.** The solver checks coupled RC reduction against full-network delays and crosstalk peaks, compares buck and LDO envelopes with switching cycles and measures transient droop and wire currents on RC power grids.
- **RF and co-simulation.** Two-tone harmonic balance estimates IM3 and intercept points. A 128-port test checks sampled Touchstone passivity through 28 GHz. Rust digital hosts can exchange V4 frames in process.
- **Verification.** [`zams-fair-bench`](tools/zams-fair-bench) adds seeded PEX meshes and ngspice pre-master-48 provenance. See the [release notes](.github/release-notes/v0.44.0.md) for examples and limits.

## 0.43.0 (2026-12-26)

- **Transient solves.** `zams sim --sparse-lu-mode cross-stage|full|stale-lu-gmres` controls factor reuse. Choose `--ordering-policy amd|auto-pex|nd` independently. On eligible PEX networks, `auto-pex` selects nested dissection only when symbolic fill drops by more than 10% versus AMD. When the solver API speculatively skips Newton refactorization, its error bound covers a single linear solve. Check trajectory error separately.
- **RF power sweeps.** `zams hb --drive-amplitudes` sweeps a SIN voltage source selected with `--drive-source`. Harmonic balance recycles a GCRO-DR subspace between levels and reports gain, HD2, HD3 and THD at each level. The first 1 dB gain drop gives input P1dB in peak volts.
- **EM and IR drop.** `zams emir --solver auto|direct|amg` adds smoothed aggregation algebraic multigrid (SA-AMG) for grounded RC grids. Use `--solver amg --self-heating` to check steady and transient wire temperature rise.
- **Co-simulation.** `zams cosim --wire-format hex|binary-batch` enables binary batches with compatible V4 stdio runners. Hex remains the default.
- **Yield and device models.** High-sigma analysis uses defensive mixture importance sampling to estimate the chance of failing any of several specifications. The solver batches eight Monte Carlo transients on a shared time grid and adds 8-lane SIMD evaluators for reduced FinFET and RF compact models.
- **Interconnects.** Reduce passive RLC networks with SPRIM and audit or project sampled Touchstone data for up to 256 ports. Modal RC reduced-order model (ROM) certificates check passivity and step response.
- **Power and memory.** The solver API certifies fixed-clock PMIC load-step envelopes. For 6T SRAM arrays, it folds dormant MOS1 cells into shared bitline loads and replays intervals that fail validation.
- **Benchmarks and guides.** The standalone [fair benchmark harness](tools/zams-fair-bench) pairs timings with waveform accuracy checks. The [pre-1.0 guides](https://github.com/ds54e/zams/blob/04d2c8a1d29d2d9a430e693bbc62da4386c3c26b/README.md#guides) now share a task index with [llms.txt](https://github.com/ds54e/zams/blob/04d2c8a1d29d2d9a430e693bbc62da4386c3c26b/llms.txt). See the [release notes](.github/release-notes/v0.43.0.md) for examples and limits.

## 0.42.0 (2026-12-26)

- [Five SKY130 SAR ADC conversions](docs/benchmarks-history.md#v0420-sky130-11-bit-sar-adc) covered `ax` and `mx` on Full-RC and C-only extractions. All four runs matched 5/5 codes and retained the v0.41.0 trajectories at 0 ULP.
- `sens --design` accepts `--source` for AC. Single-analysis commands accept ngspice `.control` settings such as `set num_threads=4`. `study --help` lists `equiv --pvt`.
- Stdio co-simulation separates startup and simulation budgets from control deadlines. The optional Celox runner now uses 0.19.0.
- The [99 hardening and speedup lanes](.github/release-notes/v0.42.0.md) include modal AC and Twiss noise, AMG DC with compact MOS loads, compiled OSDI scatter and stricter deck, waveform and checkpoint validation. Updated the native BSIM4 notices to `Apache-2.0 AND ECL-2.0`.

## [0.41.0] - 2026-12-26

- **SKY130 11-bit SAR ADC.** The [five-conversion study](docs/benchmarks-history.md#v0410-sky130-11-bit-sar-adc) covered `ax` and `mx` on Full-RC and C-only extractions. All four runs matched 5/5 codes. Full-RC `ax` and both C-only trajectories matched v0.40.0 at 0 ULP. Full-RC `mx` changed trajectory, with 247.7 ps maximum edge error and 45.48 mV RMSE.
- **Transient solver.** Per-component Lanczos3D certification and modal evolution took Full-RC `mx` from 16,714 physical interior rows to zero. The inner loop skips padding and empty charge rows. Sparse LU pairs panel updates, streams contiguous stamps and skips empty triangular sweeps.
- **Built-in BSIM4.** The safe Rust `Lane8` structure-of-arrays engine measured 161.5 ns/device for residuals and 291.5 ns/device for full evaluation. [Qualified level 54 and 14 cards](docs/pdk.md#built-in-bsim4) work without OSDI in `zams sim`, `zams check --erc` and the convergence doctor (`zams why convergence`), including mixed MOS1 decks.
- **RFIC and linear analyses.** `.sp`, `.hb`, Floquet phase noise and PNoise matched their references at 0 ULP. `.ac`, `.stb` and `.noise` share complex LU schedules and noise refinement.
- **Extracted RC.** Tested AMG-PCG for cold DC on a 100,000-node, 40-layer mesh. [`zams pdk rc`](docs/pdk.md#passive-rc-export) exports a passivity-certified reduced-order model (ROM) as SPICE and Touchstone files.
- **Parallel transients.** [`zams sim --clock-period`](docs/cli.md#parallel-clock-windows) verifies Parareal windows in order. A separate solver API supports coarse serial seeding for non-periodic windows.
- **Experimental VX.** Guarded CMOS scheduling and charge correction across channel-connected components were tested on SKY130 B01. All 237,330,033 VX state words matched at 0 ULP across 1, 4, 8 and 12 threads. See the [20 release highlights](.github/release-notes/v0.41.0.md) for scope and benchmarks.

## [0.40.0] - 2026-12-26

- **SKY130 11-bit SAR ADC.** The [five-conversion study](docs/benchmarks-history.md#v0400-sky130-11-bit-sar-adc) covered `ax` and `mx` on Full-RC and C-only extractions. Both presets matched 5/5 codes on each extraction. All four trajectories match v0.39.0 at 0 ULP.
- **Transient solver.** Portable BSIM4 batches use worker-local parameter caches and runtime AVX2 or AVX-512 dispatch for device loads and TRAL interpolation. Reduced Newton streams passive histories, screens short rows and batches four LDL columns. Certified `mx` latency now covers GF180MCU and other supported planar BSIM4 models.
- **Co-simulation.** [Frozen AC and Tian stability](docs/cosim-checks.md#frozen-ac-and-loop-stability) use the settled analog state and digital drives at committed exchanges. [MAP v4](docs/cosim-checks.md#map-v4) adds rail hysteresis, isolation clamps, four-state `X` propagation and CKP4 replay of isolation state.
- **Design studies.** [`zams study center`](docs/schemas.md#deck-driven-centering) verifies candidate parameters against deck corners. The divider example gains 168.75 mV of margin. PVT and Monte Carlo sweeps share execution tapes and symbolic LU plans with 0-ULP agreement.
- **Solver and verification.** Pipelined Parareal clock windows now support parallel execution. The release includes a width-generic Rust BSIM4 reference, deterministic AMG-PCG, passivity-certified RC model export and accuracy tests for 6T SRAM, a transistor PLL, a 32-island grid and FastSPICE traps. See the [release notes](.github/release-notes/v0.40.0.md) for test conditions and scope.

## [0.39.0] - 2026-12-26

- **SKY130 11-bit SAR ADC.** The `mx` preset reduced ringing retries and work per transient step. Waveform RMSE fell by 11% on Full-RC and 16% on C-only. Both `ax` trajectories match v0.38.0 at 0 ULP. See the [five-conversion results](docs/benchmarks-history.md#v0390-sky130-11-bit-sar-adc).
- **Sparse LU and cold DC.** Both `ax` and `mx` use a compact LU root kernel. Workers share symbolic plans and specialize solves for blocks of order 1–4. Cold DC reuses the resistive interior factor on 3D RC meshes.
- **RFIC studies.** [`zams study rfic`](docs/schemas.md#rfic-study-plans) grades gain, noise, stability, compression, IP3 and power amplifier efficiency across process, voltage and temperature corners. Examples cover SG13G2 HBT and CMOS devices.
- **Loop stability.** [`zams sim --stbtimes`](docs/schemas.md#frozen-state-loop-stability) measures Tian loop gain at settled transient states and checks for closed-loop right-half-plane poles.
- **Experimental solver work.** Clock windows can restart reduced Newton without changing the live state during capture. Exact Newton corrections validate surrogate predictions, and KCL error bounds govern dormancy for nine-node BSIM4 devices. See the [release notes](.github/release-notes/v0.39.0.md) for scope and limits.

## [0.38.0] - 2026-12-26

- **Five-conversion SAR ADC benchmarks.** Both `ax` and `mx` match all five codes on Full-RC and C-only extractions. See the [cached ngspice-47 baselines and waveform errors](docs/benchmarks-history.md#v0380-sky130-11-bit-sar-adc).
- **OSDI execution.** A flat-offset, register-fused execution tape handles five-row Schur elimination and endpoint assembly with 0-ULP parity from 1T to 20T. All four SAR trajectory hashes match v0.37.0.
- **Extracted networks.** Opt-in single-point block Lanczos reduction in [`lanczos3d.rs`](crates/zams-solve/src/circuit/lanczos3d.rs) was tested on a 35,000-node 3D RC+CC BSIM4 transient. Failed checks trigger an exact PassiveSchur retry.
- **Frontend startup.** Indexed protected-node lookup, shared identical leaf definitions and overlapping independent work preserved 0-ULP parity on the SAR deck.
- **Co-simulation.** A portable host monitor checks power domains, brownouts and resets across `icarus`, `verilator`, `ghdl`, `nvc` and `xezim`. SKY130 gate-level power-pin checks require a live canary response. See the [release notes](.github/release-notes/v0.38.0.md) for setup and limits.

## [0.37.0] - 2026-12-25

- **Unified SAR ADC benchmarks.** Both Full-RC and C-only cover 5 conversions (`976.5625 ns`) on AWS EC2 `c8a.2xlarge`, with 8 threads. All four pairs match 5/5 ADC codes. See the [measurements and waveform errors](docs/benchmarks-history.md#v0370-sky130-11-bit-sar-adc).
- **Portable BSIM4 SIMD.** Runtime-dispatched AVX2 and AVX-512 residuals and Jacobians, deterministic packed exp/log and compact tails preserve 0-ULP scalar parity. Symbol-scoped archive checks keep the baseline portable.
- **Solver work.** OSDI packs Schur scatter and 5-row private recovery. Per-net voltage offsets reduce Full-RC interior refinement attempts to 994 (`ax`) and 319 (`mx`), all recovered. Compact LU uses fixed-order 4-column supernodal updates, chords bound currents before expansion, and TICER eliminates eligible tee nodes.
- **Startup and experiments.** Literal RC streaming and shared passive-cell bindings reduce parser and binding work. Modal RC reduction and dithered clock-window foundations remain experimental and opt-in. The [release notes](.github/release-notes/v0.37.0.md) describe verification and limits; the [roadmap](docs/roadmap.md) records the next solver and design-workflow priorities.

## [0.36.0] - 2026-12-25

- **Post-layout transients.** On the SKY130 11-bit SAR ADC, `ax` and `mx` matched all sampled codes on Full-RC and C-only extractions. Signoff edge times and RMSE matched v0.35.0 at 0 ULP. See the [measurements and waveform errors](docs/benchmarks-history.md#v0360-sky130-11-bit-sar-adc).
- **Solver changes.** OSDI reuses packed private Schur factors across limiter restores. Reduced Newton parallelizes passive interior expansion. BSIM4 streams evaluations and supports resident `ax` Jacobian overwrite with an additive fallback for legacy `rc.1` libraries.
- **Stability and RF.** Event Floquet checks guard against numerical damping of growing modes and use a sparse energy certificate above 256 charge rows. Average PNoise corrects stationary flicker folding. MOS1 cycle power includes private drain and source resistance.
- **Devices and PDKs.** `dc --gm-id` honors X-line `m=` and scales per-copy quantities. `op --info captab` includes diode, JFET and expression capacitances. `pdk check-bin` filters for OSDI instances. BSIM4 qualification retries roundoff-sized current mismatches at 125 °C.
- **Numerical reliability.** Helix column refreshes are transactional. Reduced Newton reproduces pivot choices on restart, and checkpoint capture handles collapsed BSIM4 limiter inputs. EMIR checks account for voltage cancellation, macro characterization integrates pin and rail currents, and mixed-signal timing retains coincident hold checks.
- **Variation and Spectre.** Monte Carlo preserves small variances under strong correlation. Joint failure scoring honors actual comparisons and deck assertions, even with unresolved observations. Spectre sampling defers probe-dependent `bsource` calls while binding scalar parameters. See the [release notes](.github/release-notes/v0.36.0.md).

## [0.35.0] - 2026-12-25

- **Post-layout transients.** On the SKY130 11-bit SAR ADC, `ax` and `mx` matched all sampled codes on Full-RC and C-only extractions. See the [measurements and waveform errors](docs/benchmarks-history.md#v0350-sky130-11-bit-sar-adc).
- **Solver changes.** OSDI uses more workers for large device banks and preserves eligible tangents across rollback. Passive Schur blocks compile in parallel and use a division-free residual screen and compensated Dekker products. The `ax` solver fuses charge and history work and parallelizes LTE checks. Compact and Helix LU use checked narrow indices. Rail-less LDL uses GTH compensation and reuses pivot reciprocals. Regenerate reduced-Newton checkpoints after upgrading.
- **Inputs and models.** Analog checkpoints validate numerical state and share a read/write size bound. `EXP` tails, FIFO handling, parameter tables, Verilog-A integer powers and signed-zero derivatives have new regression coverage. Spectre translation corrects `mos1` defaults and junction areas, `bsource` expressions, BSIM-CMG model values and batch controls.
- **RF and noise.** Harmonic balance and PNoise preserve pinned hubs and check AC-coupled stages. Zams rechecks 64-port passivity, preserves dispersive RLGC jumps and scales VBIC 1.3 and PSP103 noise for parallel devices.
- **SPICE and studies.** Corrections cover study ordering, `.meas` and `.control`, globals, signed powers, dependent sweeps, behavioral storage multiplicity, diode tunnelling and flicker noise, JFET and capacitor startup, `W` switch scaling and `.options res2dw=1`.
- **Verification.** The [release notes](.github/release-notes/v0.35.0.md) cover at least 41 confirmed fixes and 146 new regression tests. Zams v0.35.0 passed at least 4,718 workspace and integration tests per profile (dev and `--release`). All 28,940 decks passed across 27,500 metamorphic checks and 1,440 ngspice-47 differential comparisons.

## [0.34.0] - 2026-12-25

- **PassiveSchur reduced-Newton unlatch (Wave 1).** The `PBORDER4` policy reuses cached factors for up to two steps of compensated FP64 interior refinement. If a frozen endpoint fails to expand, Zams restores the previous iterate and retries with the live tangent. The residual and failure limits stay unchanged.
- **SKY130 11-bit SAR ADC.** On the 23,742-node Full-RC extraction, both presets recovered 100% of attempted refinements. The `ax` profile recorded zero fallbacks. See the [benchmark guide](docs/benchmarks.md) for waveform errors and older results.
- **Multi-test studies.** `zams study equiv --pvt` compares paired recordings at each process, voltage and temperature corner. A study manifest can forward a scalar calculation from one test to another with `from_test` for the same point and trial.
- **Variation and trim.** `zams check scope` finds ineffective or incorrectly shared process and mismatch draws. `zams study trim` searches a discrete code range at each corner and reports saturation.
- **Memory and fault coverage.** `zams study sram` measures 6T hold and read static noise margins, write margin and joint Monte Carlo yield. `zams study faults` injects shorts, bridges and parameter changes one at a time and measures diagnostic coverage.
- **Electro-thermal aging.** Multi-zone thermal networks model heat spreading between devices. Calibrated laws add duty-dependent BTI recovery and lucky-electron HCI. The `spatial_thermal` tests cover coupling and invalid networks.
- **Frozen-state AC.** `zams sim --actimes` runs the deck's AC sweep at settled transient states. Settlement checks apply separate voltage and current roundoff floors. The current floor scales with local KCL terms to account for cancellation in branch currents. Unsettled snapshots omit AC results and cause exit 5.
- **Deck checks.** `.assert` and `.biaschk` apply to selected trim codes, SRAM trials, fault-free reference circuits and AC snapshot runs. Unresolved SRAM trials count against yield.
- **Channel checks.** `zams check si` grades loss, crosstalk, pulse and eye masks directly from fitted Touchstone channels and includes fit uncertainty in the reported intervals.

## [0.33.0] - 2026-12-25

- **Numerical error bars.** `zams sim --error-bars` repeats a transient on a tolerance ladder and grades `.meas tran` results against one-sided or two-sided limits. A bar that reaches a limit is unresolved.
- **Signal-integrity masks.** `zams check si` grades measured passivity, TDR, impedance and eye intervals from a JSON file.
- **Studies.** `zams study center` steps a linearized worst-case-distance surrogate within a fixed budget. `zams study power-fsm` replays sampled rails through power-domain states and checks the expected final states.
- **Touchstone.** Deck n-ports read and causally fit up to 64 ports instead of 32. `zams sp step` writes the step, ramp or pulse response of one scattering entry.
- **Envelope metrics.** `zams rf --engine envlp` and `zams hb --envelope` report EVM, ACPR, AM/AM, AM/PM and occupied bandwidth, with optional EVM and ACPR limits.
- **MAP v4.** Co-simulation pin maps with `schema_version` 4 add voltage snapshots and named supply rails. Isolation, hysteresis and four-state supplies are rejected. Version 3 maps still work.
- **Delayed n-ports.** Adaptive transients continue through wave arrivals instead of stopping at the minimum step. Arrivals within rounding error of a breakpoint share its time point, and delayed averages keep constant waves constant over very short steps.
- **Reliability.** Nested SPICE includes and subcircuits are counted before they expand. Plan, map, config and table readers reject named pipes and oversized files. Study locks and campaign manifests cannot be written above the size at which they can be read.

## [0.32.0] - 2026-12-25

- **Waveform equivalence.** `zams study equiv` compares one signal from two recordings within voltage, time and glitch limits. RNM traces use zero-order hold, and `--autonomous metrics-only` compares period, jitter and harmonics of oscillators.
- **Flight recorder.** `zams sim --flight-record FILE` writes a binary trace of every accepted step. [`scripts/flight_diff.py`](docs/verification.md#numerical-flight-recorder) reports the first step where two traces differ.
- **Post-layout solving.** `--reduced-newton auto` enables passive reduction for large RC networks that fit its limits. Eligible symmetric AC systems and reduced passive interiors use LDLᵀ factors, with LU as the fallback for AC. Noise sweeps stream their solutions.
- **Reduced-Newton cache.** Shared symbolic factors are no longer charged to every cached Schur system, the factor cache limit rises from 256 MiB to 1 GiB, and boundary right-hand sides are solved in parallel with identical bits at any thread count. A 35,344-node 2D RC-mesh PEX transient had 13 µV RMSE with `mx` and 2 µV with `ax`.
- **Extracted SAR ADC.** With `--preset ax --step-ladder on` at `reltol=1e-4`, a full-RC SKY130 11-bit SAR ADC transient reproduced code 947 with an edge error of −4.82 ps and RMSE of 1.154 mV. See the [post-layout results](docs/benchmarks-history.md#v0320-post-layout-transients).
- **Solver overhead.** Linear RC stamps separate static matrix entries and pack indices into `u32`. Sparse LU partitions subtrees more widely and shares a bounded scatter-offset cache.
- **Newton certification.** With ax, mx or `ZAMS_FAST_SOLVE=1`, direct transient corrections defer the weak-island and residual checks until convergence. No stage is accepted before they pass. A failed check restores checked solves for the rest of the stage. cx and DC keep every check.
- **Transient presets.** mx evaluates the first step after the DC operating point without table approximation, which prevents the time step from collapsing. An explicit cx preset now prunes unobserved capacitor stubs that carry no current.
- **Reliability.** Verilog-AMS elaboration stops at 1,048,576 module instances with `VAMS-ELAB018` instead of exhausting memory. Spectre and SPICE decks have matching limits on subcircuit instances, and repeated Spectre includes are bounded. Stepped `.op` tables without output signals are well formed. `zams why` ignores keywords in deck paths. Campaigns on Windows resolve an input again if it is replaced while being opened.
- **Library cores without a CLI.** The source tree adds tested kernels for error bars, MAP v4 parsing, signal-integrity masks, design centering, power-domain state machines, 64-port Touchstone files, passive step responses and RF envelope metrics. No command uses them yet. Pin maps remain at `schema_version: 3`.
- **Continuous integration.** Integration tests are consolidated into fewer binaries and the CI matrix is split into parallel jobs.

## [0.31.1] - 2026-12-25

Patch release superseding the unpublished `v0.31.0` tag (whose release packaging job failed on a stale schema assertion in `scripts/archive_smoke.py`).

- **Release packaging.** Update `scripts/archive_smoke.py` to expect `zams.result/2` from `zams demo --json` so cross-platform release archives verify and publish cleanly.

## [0.31.0] - 2026-12-24

- **PMIC studies.** Run supply rejection, load and line steps, soft start, short circuit and safe operating area checks from a manifest. Measure peak power and time beyond stress limits.
- **Switching stability.** Compare stepped-sine FRA with event-aware PAC and PSTB on a periodic operating point (POP). Clustered Floquet analysis checks critical modes on two meshes.
- **BSIM4 reproducibility.** The optional deterministic math library adds pure Rust `atan` and `log1p` for OSDI models.

## [0.30.0] - 2026-12-24

This hybrid release bundles v0.29.0 and v0.30.0 in one binary.

- **v0.29.0 variation and yield.** Search worst-case corners and distances, attribute mismatch, stop Monte Carlo campaigns sequentially and export pygmid lookup tables in MATLAB format. Transfer-function sweeps report CMRR and PSRR.
- **v0.30.0 converters and noise.** Measure ADC spectra, INL and DNL, estimate comparator noise and crossing jitter with transient adjoints, run clocked OSDI noise and calculate integer-N PLL noise budgets.
- **Simulation corrections.** Spectre Gaussian draws have no implicit four-sigma cutoff. Accepted-grid RAW files retain the settled sample at coincident timestamps. Monte Carlo moments and quantiles ignore nonfinite observations.

## [0.28.0] - 2026-12-24

This hybrid release bundles v0.27.0, v0.27.1 and v0.28.0 in one binary. There is no standalone v0.27.0 binary.

- **v0.27.0 co-simulation.** CKP4 records the requested and actual checkpoint ticks. Regenerate older checkpoints with `cosim --save-at PS FILE`. Use `--held-drive` to continue analog simulation with fixed digital drives, check RNM voltage drift and export scoped FST waveforms for GTKWave and Surfer.
- **v0.27.1 branch studies.** Supply a digital stimulus timeline (DTL) with `--branch-stim` or run multiple timelines from a shared checkpoint with `zams study branches`.
- **v0.28.0 macro cell characterization, Phase 1.** Measure state-dependent leakage and hidden internal power, then check Liberty timing with OpenSTA 3.1.0. DFF and latch clock energy integration starts at 3.5 stimulus periods to exclude the preceding data transition. Charge measurement windows are unchanged.

## [0.26.0] - 2026-12-24

This hybrid release bundles the v0.25.0 work into v0.26.0. There is no separate v0.25.0 binary.

- **v0.25.0 performance and extraction.** M58 reduces overhead on small decks. Stitch hierarchical DSPF parasitics, group noise contributions with `--group-by` and trace extraction problems with `why pex`.
- **v0.26.0 diagnostics.** Use `why convergence` to investigate solver failures and `check --erc` (M71) to find static and transient electrical rule violations.
- **v0.26.0 analysis.** Search for multiple operating points with `dc --all-op` (M72) and inspect feedback paths with `stb --loops` (M73). Nonlinear EM/IR and SOA checks refine transient steps to capture short shoot-through peaks.
- **v0.26.0 Spectre compatibility.** Phase alone supplies zero AC or PAC magnitude. Spectre powers associate right, unary signs bind before powers and relational operators bind before equality. SPICE keeps its existing rules.

## [0.24.0] - 2026-12-24

- **Co-simulation.** Upgrade companion runners to `ZAMS_COSIM_RUNNER_V4` and migrate pin maps to `schema_version: 3`. Older maps report the fields to move. Connect multiple analog islands and select analog and RTL signals for recording.
- **Timing and events.** Use `--verify-timing` to repeat timing checks with finer steps. Inspect recorded transitions with `wave query --events`. Run supported Verilog-AMS event models without LLVM.
- **Transient accuracy.** Built-in RC circuits using TR-BDF2 now honor `.options trtol`. Smaller values tighten the local error budget. Omitting the option preserves the default of 1.

## [0.23.0] - 2026-12-24

- **M47.** Analyze high-Q crystal and MEMS oscillators with autonomous harmonic balance. Check startup, mode crossings and transverse stability with `--resonator` and `--fund-band`.
- **M48.** Fit TCXO drift, verify VCXO tuning gain and measure DCO linearity with `study pss --engine hb --trim`. Report oscillator yield, phase-noise contributions, jitter and Allan deviation.
- **M49.** Use event shooting to distinguish single-period jitter from long-term diffusion. Include measured tank noise, sweep load mismatch and predict weak injection locking.

## [0.22.0] - 2026-12-24

- **M44–M46.** Validate commercial decks, inspect operating margins and capacitances, and run reproducible [multi-test studies](crates/zams-cli/examples/study.md).
- **Interoperability.** Install portable `zams.osdi-bundle/2` archives, stage supported PDKs without Python, simulate built-in JFETs, use ngspice batch mode and export NumPy arrays.
- **#844.** Invalid check manifests now produce one JSON error document and exit 3 with `--json`.

### CLI migration

| Earlier interface | Current interface |
| --- | --- |
| Write error 5, unresolved measurements 1 | Output errors 6, inconclusive 5, failed checks 1, usage 2, input 3, execution 4 |
| `zams.result/1` and command-specific JSON | `--json` emits `zams.result/2` with `summary`, `runs[].table`, `checks`, structured diagnostics and artifacts |
| `pvt`, top-level `pac` and `pnoise` | `study sim/pss/mc`, `pss --pac` and `pss --pnoise` |
| Top-level analysis aliases and `wave slice` | Grouped commands and `wave query` or `wave export`. The `tran` alias remains |
| Informational map limits | Declared timing checks bind by default. Editing a map to add `report_only` invalidates its checkpoints |

## [0.21.0] - 2026-12-24

- **M42 · Timing views.** [`char --verify-views`](crates/zams-cli/examples/characterization.md#verify-timing-views) compares ngspice, OpenSTA and Icarus SystemVerilog measurements at nominal and reduced supplies. A separate nominal-rail check perturbs Liberty output currents to distinguish OpenSTA `ccs_ceff` consumption from NLDM fallback. Check the report’s `ccs` field even when the timing comparisons pass. Receiver capacitance consumption remains unverified.
- **M43 · Post-layout paths.** [`check --sta-paths`](docs/sta-paths.md) measures frozen OpenSTA paths with quiet and switching neighbors. It handles shared aggressors across SPEF nets and checks delays against standalone ngspice. Optional SDF output escapes Verilog names and reports conflicting delays on shared arcs. The [OpenROAD workflow](scripts/sta_signoff.sh) requires separately qualified models and routed inputs.
- **M43.1 · Structural Reset VIII.** Shared characterization grids, ramp timing, threshold interpolation, SPEF connectivity and cell arc parsing for simulation and SDF output.

- **Periodic stability and noise (#847–#852).** Poincaré shooting checks continuous growth and mesh-aligned crossings. Driven HB, QPHB, forced PSS and PAC withhold unstable or unresolved results. Two-tone noise honors white-only selection and checks omitted conversion energy on an independent grid.
- **Reliability and device support (#853–#856).** EM/IR refines signed averages, RMS and peaks. Analysis preflight shares device restrictions with execution. Periodic loop gain supports voltage-driven probes. DC winding currents recognize powers of one.
- **Workflow corrections (#857–#859).** Fixed aging source order, power probe handling, repeated RF diagnostics, linear sweeps from DC, simultaneous contacts and active-low switches. Help lists seven more commands. BSIM4 uses the configured adapter mode.
- **G1–G5.** See the [release notes](.github/release-notes/v0.21.0.md) for exit codes, independent numerical checks, current-limit intervals, preflight and regression controls.

## [0.20.0] - 2026-12-23

- **M39 · Periodic small-signal analysis.** Matrix-free LPTV PAC, PXF, PSP and PSTB matched bit for bit at one and 20 workers through [50,000 nodes](bench/m39.md). PSTB uses dense QR through 64 unknowns, then checks the eight leading Arnoldi multipliers against the transpose projection, with dense fallback through 512. A marginal or growing mode coupled to the grounded probe blocks the report.
- **M40 · Two-tone RF.** QPHB certifies both IM3 products by refining order and grid density, extrapolates IIP3 to zero drive and reports single-tone and equal-power two-tone P1dB. QPNOISE requires a stable common period and checks translated frequencies against measured channel bandwidth. See the [500-node rerun](bench/m40.md).
- **M41 · Event-driven Poincaré shooting.** `pss --poincare` follows switch events on a fixed mesh. Use `--section` for an autonomous return. Both grids must follow the same event path and pass the Floquet stability check. Unstable or undecidable modes block output. [Test cases](bench/m41.md) include buck, boost and inverting buck-boost converters.
- **Cycle energy.** `--power-breakdown` uses the same stability gate and emits signed per-instance electrical energy and average power as CSV. Both meshes must balance within 0.1% of delivered energy. Flow, charge and total energy must agree to 0.1% of the row scale plus one millionth of delivered energy. Ideal zero-resistance switches are unsupported.
- **M41.1 · Structural Reset VII.** Shared Arnoldi projection, GMRES updates, channel noise accumulation, shooting tolerances and noise reporting across the RF analyses.

- **Driven stability (P0-B).** Floquet checks guard driven HB and QPHB against unstable converged solutions.
- **16 corrections after v0.19.0 (#830–#843, #845–#846).** Repaired reactive design derivatives, mixed Norton and logic checks, Gear at pulse corners, parallel flux laws, source-tree stress checks, passive fitting, compatibility diagnostics, sine peak detection and single-point DC comparisons. Updated output errors, probe guidance, PDK and runner help, and worker limits. See the [release notes](.github/release-notes/v0.20.0.md).

## [0.19.0] - 2026-12-23

- **M36 · Parasitic extraction.** Flat and hierarchical SPICE decks can stream runs of resistors and capacitors with interned names. The CLI tries supernodal sparse LDLᵀ on eligible linear RC transients above 32 unknowns. It checks pivots and the full system residual, then falls back to LU if certification fails. Library callers can opt in with `Config::spd_ldlt`. See [qualification and limits](bench/m36.md).
- **M37 · Device evaluation and convergence.** Grouped OSDI storage and flat scatter reduce indirect memory access. MOS1 evaluation batches independent devices for SIMD. Fixed `--tral on` at tight relative tolerances and Gear restarts at waveform corners. Two optional DC recovery stages use implicit pseudo-transient continuation and latch feedback groups. Both are off by default.
- **M38 · Analysis compatibility.** `compat --analysis` and execution share element checks with source locations. Parallel inductors preserve initial flux differences under UIC. DC and 0 Hz AC now use zero flux difference, changing the reported branch currents for parallel windings. Harmonic balance integrates repeating PWL sources over whole cycles. Unsupported LAPLACE forms, FREQ tables and Verilog-A `$table_model` now have explicit diagnostics.
- **M38 · OSDI archives.** Added reproducibility checks and signed archive verification for Linux x86-64 and ARM64, macOS ARM64 and Windows x86-64. The checked-in key verifies test fixtures. [Release signing](docs/verification.md#verify-the-result) still requires approved inputs and a production key. No signed binaries accompany this change.
- **M38.1 · Structural Reset VI.** Shared the compact element inventory across model binding and compatibility checks, and unified N-port diagnostic locations.
- **28 post-v0.18.0 dogfood fixes (#802–#829).** SOA and assertion checks now evaluate the monitored component even with an unrelated capacitor (P0 #811). Split-rail `ee_abs` drives reference ground (P0 #821). Other corrections cover eye tails, sensitivity, EM/IR, cell characterization, importance sampling, stability margins, signed flicker noise, HDL timing and assertion reporting. Zams v0.19.0 ships unsigned `SHA256SUMS` and no prebuilt OSDI bundle.
- **Breaking change to nonlinear assertions (#811).** A capacitor or inductor no longer establishes that a transient peak was resolved. Even a generous limit on a switching inverter output can now give `UNKNOWN` when no excess is observed. This also applies to nonlinear transients driven by initial charge or flux. For a mandatory assertion, `sim --soa` and direct runs then exit 1 and `check` exits 5. See [dynamic limits](docs/reliability.md#dynamic-limits-and-aging).

## [0.18.0] - 2026-12-23

- **M30 · Cell characterization.** `zams char --liberty` generates NLDM and CCS tables. `--ibis` generates IBIS v5 models. Warm and cold characterization matched at 0 ULP on the regression cells.
- **M31 · Electro-thermal analysis.** Added coupled thermal RC networks and adjoint sensitivities. `zams emir` checks static and transient PDN voltage drops and wire currents for electromigration. A compensated residual check recovers adjoint solves on long supply rails. The 109k-node PDN regression produced bit-exact wire currents and voltage drops across 1, 8 and 20 workers.
- **M32 · Compact models.** Added five- and six-pin OSDI MOS support, GaN HEMT coverage and 150 CMC QA tests with mock descriptors. The ASAP7 7 nm showcase uses predictive models without foundry silicon validation.
- **Breaking change · Co-simulation runners.** Zams now requires [ZAMS_COSIM_RUNNER_V3](docs/cosim.md#runner-protocol-and-backend-parity) and rejects V1 and V2 runners. Upgrade companion runners and remove the discontinued `--digital-protocol` option from scripts.
- **M33 · Co-simulation.** EEnet and SystemVerilog real-number modeling (SV-RNM) support a 1 GHz clock over sampled VPI. The feedback guard fails closed with `COSIM-OSC`. Protocol tests exercise I2C, SPI, UART, JTAG and QSPI transactors.
- **M34 · Reliability.** Added 6σ importance sampling with a veto for off-axis cliffs and NaNs, `.assert` and safe operating area checks, and BTI/HCI MOSFET aging.
- **M35 · Design sensitivities.** `zams sens --design` computes adjoint and direct design-variable sensitivities. Divider gradients agreed with centered finite differences to ≤ 2.3e-9 relative error. The [experimental `zams opt` optimizer](bench/opt/RESULTS.md) remains outside the public CLI.
- **M35.1 · Structural Reset V.** Consolidated CLI report generation and input validation and reviewed native OSDI invariants. Results for 10,000 randomly generated netlists matched at 0 ULP across concurrent worker counts.
- **22 post-v0.17.0 dogfood fixes (#780–#801).** Corrected adaptive-grid `wave summary` RMS and transition counts, statistical eye alignment under delay, transient adjoints, MOS1 multiplier sensitivity, lossy S2P and coupled S4P vector fitting, the differential `stb` phase floor, SPEF wire attribution and DEC spacing. Fixed `absdelay` noise isolation, 64-bit `.trannoise` seeds, capacitance cancellation, MOS1 `noise --top-k`, Spectre `dc` sweep isolation, `compat` and `check --json` parity, Fourier plot preservation, transient thread limits and broken-pipe handling.

## [0.17.0] - 2026-12-23

- **M26 · Linear solves and CLI reports.** Deterministic partitioned LU supports block-bordered `solve_transpose`. SRAM and PDN qualification covers 100k–500k unknowns with 0 ULP variation at tested thread counts from 1T to 20T. The shared CLI JSON envelope carries `schema_version`, `status`, `units` and `provenance`. Existing flat reports retain their formats.
- **M26 · Extracted circuits and transients.** Magic PEX retains negative capacitances that pass the exact positive semidefiniteness (PSD) test, subject to roundoff. GTH elimination keeps shunts separate from coupling terms. `LinearSlots` reuses exact LU matches in LRU order. Opt into two step sizes per octave with `--step-ladder sqrt2`. Coincident pulse corners from three sources now coalesce.
- **M27 · Sensitivity and wire ranking.** Added checkpointed adaptive transient adjoints and DC, AC and noise adjoints. The 1,024-parameter transient test checks 0 ULP agreement with the forward result. [Wire ranking](docs/sensitivity.md#rank-extracted-wires) traces `zams why --spec` and `zams sens --spef` results to SPEF and DSPF elements, including after Schur reduction of a 100k-stage ladder.
- **M28 · Noise and oscillators.** Dyadic Brownian bridges accumulate exact `i128` increments for `.trannoise`. OSDI sources support generic `1/f^α` flicker noise. Scalable autonomous PSS and Floquet PPV jitter analysis extend oscillator coverage to at least 12 cases. AC and noise include the `absdelay` phase factor `e^{-jωτ}`.
- **M29 · Channels and eyes.** Relaxed Vector Fitting supports up to 32 ports. Passivity enforcement uses a real half-size Hamiltonian and dual-NNLS residue perturbation. A subtracted Kramers–Kronig check rejects data with noncausal phase in the measured band. Use `passivity=clip` for explicit projection. Added causal, coupled `RLGC-NONMODAL` W-lines and statistical NRZ and PAM4 eye diagrams.
- **M29.1 · Structural Reset IV.** Consolidated factor, checkpoint, noise, delay and report handling. The 3 GiB LU cache budget applies only to `sqrt2`. The `off` and `on` policies retain full and half steps without that cap.

### v0.16.0 Post-Release Dogfood Fixes (#754–#779)

All 26 fixes are included.

- **CLI and parser.** Fixed analysis-specific data rows, pulse restarts, live DC checks, failed Monte Carlo rows, temperature and resistance sweeps, missing probes across `.alter` cases and Spectre initial-condition diagnostics.
- **Waveforms and CoSim.** Preserved control plots and measurements, validated Norton arguments before launch and rejected ambiguous transient source steps. Corrected differential traces, corrupt-block handling, nested CSV order, trailing Spectre directives and write-error exits.
- **Solver, RF and PDKs (#770–#779).** Fixed signed capacitance checks, inductor validation and parallel winding flux. Corrected PSP103 shooting, driven noise, phase unwrapping, zero diode `IBV` and BJT excess phase. SKY130, SG13G2 and GF180MCU regressions cover signed resistor noise, flicker scaling, isothermal operation and disabled noise.

## [0.16.0] - 2026-12-23

- **CLI and automation.** Added `zams compat` for deck validation, JSON reports for `wave summary` and `why --live`, and resumable `pvt mc` campaigns. The [contract](docs/contract.md) describes the CLI, data formats and runner protocol.
- **Netlists and measurements.** Expanded Spectre, HSPICE and LTspice support. Unknown `.options` names now stop the run. Fixed AC sweep endpoints, nested DC measurements, transient branch-current output and accepted-grid waveform replay.
- **Device accuracy.** Corrected MOS1 gate charge and sensitivities, BJT leakage scaling, and VBIC and HiCUM/L2 thermal routing and multiplicity. Transient and AC analyses support capacitance expressions with two-node voltages such as `v(1,2)` (#727).
- **IHP SG13G2.** Unused `pspnqs103va`, `psp103tva`, `r3_cmc` and `mosvar` declarations now pass validation. Instances still require matching OSDI descriptors. Four-pin VBIC `Q` cards default to `sw_et=0` and warn when this default applies with `rth > 0`. Use `sw_et=1` or `selft=1` for self-heating. Raw OSDI `N` cards retain the model default.
- **OSDI startup and replay.** Improved charge recovery at source and switch events and added deterministic OSDI 0.5 seeds. With node `.ic` and `uic`, internal nodes now follow their terminals before charge initialization. This invalidates older incremental cache entries. See [startup and thermal limits](docs/limits.md#transient-startup-and-thermal-limits).
- **Solver and extraction.** Expanded sparse factor reuse and TICER reduction of R-C-R wires with shunt capacitance. Large reductions report the worst accepted pivot error alongside sampled verification.
- **Co-simulation and output safety.** Runner discovery rejects unsupported protocol versions. JSON, waveform and checkpoint writers reject FIFOs, symlinks and colliding output paths.
- **Verification.** Added RF and bipolar model checks, a [CMOS multiplier generator](scripts/gen_c6288.py), closed-loop SAR, PLL and LDO tests, 33 real-silicon workloads and ten analog sizing tasks. Updated the inverter-chain reference for the MOS1 gate-charge correction.

## [0.15.2] - 2026-12-22

### DC operating points and RC reduction

- DC Newton now evaluates and stamps only the devices connected to the active strongly connected component (SCC). On large feed-forward logic and RC chains, assembly work scales as `O(N)` and results match full-netlist assembly at `0 ULP`. Coupled or stateful models that need a global evaluation retain full assembly.
- During DC continuation, intermediate steps with a temporary `gmin` shunt can skip linear solve checks. The solver retries with strict checks if needed and applies all acceptance checks at the final operating point.
- TICER in `MaxTau` mode skips dense Schur complement verification at the ports when reduction eliminates no nodes.

### Transient simulation

- For periodic OSDI simulations, each instance’s terminal current now sets the current-error scale for charge-free internal nodes. This prevents a surge in the number of time steps in high-frequency bipolar stages while preserving Class-C charge accuracy.
- Default `cx` with the `moderate` error preset uses the voltage error budget to decide when RC ringing needs verification. Verification reuses matrix factors across half steps. The voltage screen is disabled for `liberal` and `mx`.
- On `cx` and `ax`, set a charge floor with `.options chgtol=<value>` or select `--accuracy fast` for `chgtol=1e-14` and `trtol=7`. Explicit deck values take precedence. Neither option relaxes `mx`. Checkpoint and incremental-cache keys now include `chgtol`.
- For circuits without native `bsim4_ecl` devices, `mx` automatically enables transient device latency (TRAL) where supported and defaults to chord depth 1 while keeping SKY130 adapters on TRAL-off and chord depth 2 (v0.15.1 mx checkpoints without bsim4_ecl are rejected due to the updated policy).

### Regression checks against Zams v0.15.1

The 16-bit multiplier and 204,800-node RC+MOS chain DC operating points matched at 0 ULP. The TICER `MaxTau` grid check produced byte-identical output. The VBIC stage differed by 0.006 mV from the tight reference. Separate RC extraction checks reported maximum errors of 0.38 mV for IHP SG13G2 and 2.1 mV for SKY130.

## [0.15.1] - 2026-12-22

- `pdk install --from-archive`, `pdk doctor` and simulation now share the active model bundle. Reinstalling repairs a damaged `current` pointer. BSIM4 release archives require the batch evaluation export.
- Batch runs keep requested voltages with `.option savecurrents`, execute transfer, sensitivity and Fourier analyses in deck order, and include sweep coordinates in JSON and CSV. Unresolved measurements leave results available and return a failing exit status.
- Invalid sweep parameters, duplicate SPEF or DSPF net blocks, incompatible waveform formats and unknown MX overrides now produce errors.
- Corrected local resistor temperature in noise calculations, BJT substrate conductance, high-bias diode multiplicity and noise scaling at extreme gain.
- Co-simulation handles initial four-state clock edges, preserves non-UTF-8 display bytes and allows replacement of recognized recordings with executable permissions.

## [0.15.0] - 2026-12-22

### Characterization & PVT

- Use `--corner`, `--temp` and `--set` together to override deck settings and sweep process, temperature and parameters. Before allocation, the CLI limits sweep grids to `1_000_000` points across all `.alter` cases and `.tran` to `100_000_000` points.
- `zams mc --min-yield PCT` reports results and exits nonzero if the percentage of runs meeting all specifications falls below the threshold at any corner.
- Run `cargo test -p zams-cli --test v015_characterization_and_teeth teeth` to verify that measurement and yield checks detect ±5% changes to inputs and components. The tests include the SKY130 OTA from the [CACE signoff templates](integrations/cace/) shipped in v0.14.0.

### Solver & OSDI Improvements

- Within a `BatchPlan`, `DcopCache` shares a DC operating point across non-transient steady-state and small-signal analyses while bias inputs match. Changes to sources, parameters or temperature trigger a fresh solve. Batch results match independent runs at `0 ULP`.
- If all standard DC attempts fail, nested zero-source homotopy ramps independent sources from zero, removes temporary shunts at each step and verifies the final residual.
- OSDI models can read seven additional `$simparam` keys — `gdev`, `scale`, `shrink`, `abstol`, `vntol`, `imax` and `pnjmaxi`. During setup and evaluation, `gmin` and its alias `gdev`, `tnom`, `abstol` and `vntol` track circuit options. The fixed defaults are `scale=1.0`, `shrink=0.0`, `imax=1.0` and `pnjmaxi=1.0`.

### Incremental Mixed-Signal & Celox 0.17.0

- MX disk checkpoints preserve limiter history. Tests confirmed `0 ULP` difference from an uninterrupted run at every accepted step after restore.
- [`zams cosim --incremental`](docs/cosim.md#reuse-a-coupled-boundary) reuses a coupled prefix checkpoint by replaying digital exchanges and restoring the analog state. Use `--verify-cold` to compare against a fresh run.
- Upgraded `zams-celox-cosim` to **Celox `0.17.0`**.

## [0.14.0] - 2026-12-22

### Real-circuit open-PDK corpus I

- Added 12 Apache-2.0 [open-PDK benchmark circuits](docs/pdk.md#real-circuit-corpus) in `tests/real_circuits/`, modeled on SKY130, GF180MCU, IHP SG13G2, ISHI-kai OpenRule1um and Tiny Tapeout-style PEX. These original decks run offline by default with local MOS1 models. The corpus test checks that one- and four-thread results agree at 0 ULP.
- With `ZAMS_REQUIRE_PDK_BUNDLES=1`, the corpus test also runs live comparisons against `ngspice-47` using `bsim4_ecl.osdi` for SKY130 and GF180MCU and `psp103.osdi` for IHP SG13G2. OpenRule1um can also use a staged `bsim3v3.osdi` for LEVEL=8 comparisons.

### Zero-Python PDK installer & portable prebuilt OSDI archives

- `zams pdk install --from-archive` and `--url` run with zero Python dependency, using pure-Rust SHA-256 verification and OS-native `curl`/`tar` while keeping the root `Cargo.lock` at 65 lines and 3 external crates (named offline kit staging via `zams pdk install sky130|sg13g2|...` still invokes Python).
- Added a reproducible packaging and baseline-ISA verification pipeline for staged OSDI bundles. `.github/workflows/osdi-archive.yml` checks the source run, ELF machine and disassembly of precompiled Linux x86-64 and AArch64 libraries. `scripts/build_osdi_archive.py` packages the three libraries with `LICENSE` and `NOTICE`, compares two builds and verifies the archive manifest and SHA-256 receipt.

### SPICE3 `.raw` export for all analyses

- Enabled and tested `--raw-out` and `--raw-ascii` across all nine analyses (`op`, `dc`, `sim`, `ac`, `noise`, `stb`, `sp`, `hb` and non-cosim `mc`).

## [0.13.0] - 2026-12-22

### Co-simulation

- Celox and Veryl now use `ZAMS_COSIM_RUNNER_V2` by default. The CLI recognizes V1 runners and supports explicit selection with `--digital-protocol v1`. If you launch a v0.13.0 runner manually via `--digital-backend cmd`, pass `--digital-protocol auto` (or `--digital-protocol v2`).
- Both runners share `zams-cosim-runner-core` for protocol selection, typed port bindings (including input-only `--no-d2a` and output-only `--no-a2d` maps) and frame exchange.
- The [cross-backend parity matrix](docs/cosim.md#runner-protocol-and-backend-parity) checks four-state logic (`0/1/X/Z`), `wreal`/real values and Norton UDN (`norton_net`) contributions across Xezim, Icarus VPI, Celox and Veryl. It compares event logs, XWF2 waveforms and FST traces byte for byte.

## [0.12.0] - 2026-12-22

### Clean-slate CLI and UX

- Run `zams circuit.sp` directly. `BatchPlan` runs analyses in declaration order and infers the output format from the `-o` filename. The zero-dependency `zams demo` and direct deck runs share the `zams.result/1` result envelope for `--json`.
- We removed 11 legacy experimental commands, leaving 17 commands. See the [current command list](docs/cli.md#23-primary-commands). Quieter progress output and summary cards make results easier to scan.
- `zams op` supports multiple threads. `zams pvt` rejects conflicting output paths before running any corner. `zams mc --spec` reports yield and exits nonzero on solver failures.
- `zams check` v2 unifies waveform comparisons and measurement bounds. Waveform files (`.zwf`) and checkpoints now start with 8-byte headers `ZAMSWF2\0` and `ZAMSCKP\0`, respectively.

### Xezim-first mixed-signal co-simulation

- For SystemVerilog, `zams cosim` looks for Xezim first. Linux companion archives bundle `zams-xezim`. Compilation and simulation errors stop the run and report the cause.
- Connect SPICE loads to the Norton user-defined net type (`norton_net`) with the [Norton examples](examples/cosim-norton/). [Connection map v2](docs/cosim.md#optional-auto-connect) can auto-connect matching names while giving explicit bindings priority.
- FST and VCD exports now group signals by scope and preserve buses as vectors by default.

### Xschem and open-source EDA integration

- Run the [example circuits](examples/xschem/) in batch with `zams-ngspice` or launch simulations interactively from Xschem with the [`xschem.tcl` hook](integrations/xschem/xschem.tcl).
- PDK auto-discovery now searches `/foss/pdks` in IIC-OSIC-TOOLS. For OpenRule1um, Zams can locate model files under known PDK roots and recognizes `LEVEL=8` cards as BSIM3v3.
- Export device observables to `.raw` files for Xschem annotation. BSIM4 supports seven native operating-point variables — `ng_id`, `ng_vgs`, `ng_vds`, `ng_vbs`, `ng_cgg`, `ng_cgso` and `ng_cgdo`.
- On Windows, we recommend WSL2 with Ubuntu 24.04 for Xschem and bundled Xezim. Native Windows users can run `zams.exe` with `zams-celox-cosim.exe`.

## [0.11.0] - 2026-12-21

### Single-rate FastSPICE

Tested single-rate reduced Newton on the SKY130 11-bit SAR ADC PEX deck (`b01_4conv.sp`) with `bsim4_ecl.osdi` and default `--preset mx` settings.

All four thread counts reproduced the ngspice codes `[951, 1093, 1231, 1364, 1487]` at `0.0 LSB`. Zams waveforms were bit-identical across 1T, 6T, 12T and 20T (`0 ULP`, SHA-256 prefix `0bcebd74c14120fd`). Further multi-rate acceleration is tracked in the [roadmap](docs/roadmap.md#under-evaluation) (not currently scheduled).

### Fixes

Resolved **16/16 open GitHub issues** (#392, #393, #403, #409, #419, #430, #439, #448, #481, #482, #515, #520, #521, #525, #537 and #539). MOS1 now uses the same Ward-Dutton 40/60 charge partition in `.tran` and `.ac` (#439). Noise reporting groups typed noise sources by label and attributes contributions from BJTs, diodes and TABLE resistors to their netlist elements (#482). Native OSDI descriptor rows remain separate in v0.11.0. Another 13 fixes cover harmonic balance (HB), periodic steady state (PSS) and shooting noise.

### Qualification and experimental previews

- The [foundry primitive matrix](docs/pdk.md#qualification) passed **450/450** cases against pinned `ngspice-47` with zero skips and `0 ULP` between 1T and 4T. Each kit passed 150/150. Maximum DC relative errors were 0.000261% for SKY130, 0.0463% for GF180MCU and 1.05e-10% for IHP SG13G2. Maximum AC errors were 0.000409 dB and 0.0000445 degrees.
- `zams check` v2 supports interpolated grids and `.meas` bounds. The 18 decks in `tests/pdk_qual/` form a separate offline built-in-device smoke pack.
- [Incremental AMS](docs/netlists.md#incremental-ams) and [checkpointed transient adjoints](docs/analyses.md#checkpointed-transient-sensitivity) are experimental previews. Restoring an MX disk checkpoint in v0.11.0 could leave the limiter in a different state from a cold run (fixed in v0.15.0). The adjoint preview uses a fixed grid (adaptive stepping and sparse transpose LU remain future work).

## [0.10.0] - 2026-12-21

### Pure-SPICE Transient and DC

The SKY130 11-bit SAR ADC PEX deck (`b01_4conv.sp`) contains 1,950 MOSFETs, 2,312 MiM capacitors and 12,092 extracted capacitors.

All seven four-conversion runs (three with `ax` and four with `mx`) reproduced the five sampled ngspice codes `[951, 1093, 1231, 1364, 1487]` at `0.0 LSB`, and both `ax` and `mx` produced bit-identical (`0 ULP`) output CSV waveforms across `1`, `6`, and `12` threads. A separate one-conversion `--preset cx` run on 12T matched the golden reference waveform at `0 ULP` (`6ba212a9a4f763a3`).

- The Rust `mx_hot` Taylor bank specializes predictions by device layout before calling C. The solver publishes interior table entries directly and caches each junction separately.
- Zero-copy `eval_batch_with_bits` removes batch staging. The solver skips Schur updates when `RET_UNCHANGED_JAC` signals an unchanged Jacobian and uses sticky work-stealing to keep work local.
- DC initialization now verifies BTF blocks in parallel and caches the resulting certificates.
- `ax` now enables history-free bypass and frozen-gate promotion. The transient solver defers speculative rank certification and fuses the midpoint, history and balance kernels.

### Co-Simulation & Companion Runners

- `veryl-cosim` and `celox-cosim` now default to `--engine auto`, selecting native JIT on supported targets and interpretation elsewhere. Binary framing no longer allocates per frame.
- Celox preprocesses SystemVerilog includes, definitions and filelists (`-I`, `-D`, `-f`). It supports guarded derived clocks and three-level mixed hierarchies such as a Veryl top, SystemVerilog middle and Veryl leaf.
- Use `--digital-backend verilator` as an alias for `--sv-backend verilator`. Xezim 0.11.8 supports struct-valued ternary drivers on native `io_udn` ports.
- Download [prebuilt companion runner archives](docs/cosim.md#install-prebuilt-companion-runners) for Linux or Windows, or set `cosim-runners: true` in `setup-zams` to install both runners alongside the CLI.

### Fixed & Hardened

- Resolved 13 bugs across subcircuit handling, source waveforms, Spectre parsing, small-signal analyses, device accounting and RF simulation (#405, #407, #408, #416, #425, #427, #428, #429, #435, #438, #479, #519, #548).
- Hardened `.meas`, the Spectre frontend, the Verilog-AMS compiler and SPICE netlist parsing, expression evaluation and model binning.
- Added checks for AC, noise, pole-zero and sensitivity analyses and for co-simulation protocol messages and filelists.

<details>
<summary>Earlier releases (v0.2.0–v0.9.0)</summary>

## [0.9.0] - 2026-12-20

### External co-simulation runners

- Migrate from `zams-veryl-runner` to the external `veryl-cosim` or `celox-cosim` runner and replace `--sv foo.veryl` with `--veryl foo.veryl`.
- Run Veryl controllers with `veryl-cosim` or select `celox-cosim` for SystemVerilog and Veryl. Use `--digital-backend` to choose the engine and `--digital-bin` to select its executable.
- Build the [runners and shared protocol library](docs/cosim.md) from independent, locked Rust workspaces. The CLI retains its existing dependency set.
- The three-bit SAR regression compares event logs, XWF2 recordings and checkpoint bytes against Icarus in event and sampled modes. It also checks that each backend can resume the others’ checkpoints.

## [0.8.0] - 2026-12-20

### Pure-SPICE transient verification

Tested `b01_4conv` with `ax` at 1, 12 and 20 threads and `mx` at 20 threads.

All four configurations passed 5/5 checks with a maximum ADC code error of `0.0 LSB` against ngspice-47. The `ax` waveforms matched at `0 ULP` across `{1T, 12T}`.

The `mx` preset treats MOS channels as connected when selecting small coupling capacitors to replace with shunts. A pass-gate hold node can float when the gate turns off. Probe that node to exclude it from lumping, or use `ax` to check charge retention.

### Verification

- Verified GF180 `GNSS-00`, `GNSS-01`, `GNSS-04` and ISHI-kai `IK-01` across five process, voltage and temperature corners (5-PVT).

### Fixed

- The reduced Newton solver now checks only the omitted off-diagonal coupling terms when deciding whether to reuse a factorization. Equal voltage corrections at both terminals can no longer hide a large defect.

## [0.7.0] - 2026-12-19

### Zero-Edit SPICE/Spectre Drop-In
- SPICE and Spectre decks can use `$PDK_ROOT` and `$PDK` in include and library paths. Install GF180MCU model cards from a local bundle with `zams pdk install gf180mcu` and select the typical corner with `.lib gf180mcu typical`.
- `zams sim` supports a safe subset of ngspice `.control` commands. With no explicit CLI probe or waveform destination, `write` exports a SPICE3 raw file and `wrdata` writes a whitespace-separated table. Missing libraries and unsupported commands report the source `file:line`, including inside nested files.
- `zams sim`, `zams dc` and `zams ac` export SPICE3 `.raw` files with `--raw-out FILE.raw`. Output is binary by default. Add `--raw-ascii` for ASCII. Stepped analyses write one plot per run in `.step` order.

### Large-PEX/RC Speedup
- Large sparse blocks use the Amestoy-Davis-Duff approximate minimum degree (AMD) algorithm. Its quotient graph avoids expanding dense cliques during ordering.
- DC operating point (DCOP) initialization identifies long series RC chains in a linear pass. The solver first applies Gmin at the chain endpoints and restores the full set of shunts if that attempt fails.
- Hardened passive RC stamping and TICER reduction for 2D power delivery networks (PDNs). Regression tests compare DC voltages and pulsed IR drop against unreduced grids and check that 100,000-node mesh stamps match with 1 and 20 workers.

## [0.6.2] - 2026-12-18

### Verification
- **Coherent SAR FFT** — The 64-point and 256-point SKY130 SAR ADC runs reported a maximum code difference of `0.0 LSB` against ngspice-47 KLU. This measures the sampled ADC codes. Waveform hashes and spectral metrics are reported separately.
- **Cross-CPU/OS determinism** — The tested CPU and operating system combinations reproduced the reference results at `0 ULP`.
- **Four-backend co-simulation** — Continued checkpoint and replay coverage across Icarus Verilog, Xezim, Verilator DPI and the standalone Veryl runner. Windows replay now normalizes CRLF transcript endings.

### Performance
- **Opt-in large-PEX speedup** — Improved reuse of intermediate solver results during transient analysis. Enable RC condensation with `--condense on` and batched device evaluation with `ZAMS_OSDI_BATCH=1` on supported models. Both remain off by default.

### Benchmark tooling
- Tier-3 reports record the Zams version and explicit condensation setting, separating historical speedups from paired run timings.

## [0.6.1] - 2026-12-18

### Added
- **SV-as-Top Mixed-Signal Orchestration & Verilator DPI Backend**: Added SystemVerilog-as-top mixed-signal co-simulation (`--sv-top` / `view="veryl"` / `view="rtl"`), live Verilator `5.020+` DPI backend (`--sv-backend verilator`, gated by `ZAMS_REQUIRE_VERILATOR=1` in verification), and raw single-pin `inout wire` port bridging with deterministic contention handling.
- **First-Class Veryl Integration & Standalone Pure-Rust `zams-veryl-runner`**: Added native `Veryl.toml` / `view="veryl"` co-simulation binding and an optional SV-free pure-Rust zero-delay evaluator binary (`zams-veryl-runner` in `crates/zams-vams`) supporting bit-exact (`0 ULP`) event-log, trajectory, and bidirectional `--save-at`/`--restore` checkpoint parity across all four digital backends (`Icarus ↔ Xezim ↔ Verilator ↔ Veryl`).
- **User-Authored Verilog-AMS `connectmodule`s & Portable Neumaier `EEnet` Lowering**: Added user-authored Verilog-AMS `connectmodule` parsing, strict floating-return comparator guards, and portable Neumaier compensated `EEnet` resistance/current lowering with deterministic `{1, 20}`-thread parity.
- **Opt-In Large-PEX Transient Acceleration Primitives (Default-OFF)**: Landed experimental, default-OFF opt-in large-PEX transient solver paths (`--condense`, `--chord-depth`, `--step-ladder`, `ZAMS_FAST_SOLVE=1`, `ZAMS_OSDI_BATCH=1`, `ZAMS_OSDI_BYPASS=1`) and `--profile` condensation stage timings (`profile condense`) ahead of `v0.6.2` qualification and default promotion, leaving all default `v0.6.1` solver paths bit-identical (`0 ULP`) to `v0.6.0`.

### Changed
- **Consolidated Integration Test Architecture**: Consolidated top-level Rust integration test binaries from `150` to `44` lane-disjoint suites (`suite_l1_core`, `suite_l2_devices`, `suite_l2_rf_adjoint`, `suite_l3_frontend`, `suite_l4_cli`) while preserving all standalone allocator/memory/release targets and exact test coverage.

## [0.6.0] - 2026-12-18

### Added
- **SPICE-Top Mixed-Signal Co-Simulation**: Added full per-instance view-swapping (`spice`/`osdi`/`svrnm`/`rtl`, explicit `fallback=spice`) on unmodified SPICE/Spectre top netlists, automatic connect-module insertion (`L2E`/`E2L`/split-`Bidir`/`E2R`/`R2E`/`EE2E`), scoped IE cards (`amsd` / IEEE `config` / native JSON) with `vsup=auto`, per-bit multi-island rail resolution, and pre-simulation `--ie-report` (`table` / `json`), automatic `real`/`realtime` port wrapping, nested `-f` filelists, and a peer-agnostic Unix-socket lockstep protocol (`ZAMS_COSIM_VPI_V1` / `ZAMS_COSIM_RENEW_V1`) with `PeerStartError` startup classification and a fixed frame deadline.
- **Real Open-PDK 3-Config Co-Simulation Verification**: Verified immutable-top `all-SPICE`, `SPICE+RTL`, and single-subblock `SVRNM` co-simulation with `{1, 20}`-thread `0 ULP` determinism and bidirectional `Icarus ↔ Xezim` `--save-at`/`--restore` replay across two unmodified open-PDK hierarchical schematics (SkyWater SKY130 11-bit SAR ADC on `bsim4_ecl.osdi`, IHP SG13G2 SSTL-2 DQ pad on `psp103.osdi`) and two transistor-level SG13G2 `psp103.osdi` test circuits (Dual-LDO and Charge-Pump PLL).
- **SKY130 `bsim4_ecl` Disk Checkpoints (`--save-at` / `--restore`)**: Enabled bit-exact (`0 ULP`) disk checkpoint capture and restart (including mid-quiet-interval TRAL checkpoints) for stateless-instance OSDI models with replayable limiter states (`OSDILIM1`), while keeping truly stateful OSDI models fail-closed.
- **Zero-TOCTOU Sealed `memfd` OSDI Loading & Ownership Guards**: Hardened Linux `.osdi` verification with `F_SEAL_WRITE|GROW|SHRINK|SEAL`-sealed `memfd` loading (with `MFD_EXEC` + `EINVAL` fallback), Windows write-deny loading, and same-image ownership verification (`dladdr` on standard-ABI Unix / `GetModuleHandleExW` on Windows) for optional `ZAMS_OSDI_*` symbols.
- **Hermetic 3-Leg Public Windows CI**: Split Public CI `test-windows` into three cache-free parallel legs (`cli`, `remaining-workspace`, `static-release-smoke` running ThinLTO `+crt-static` and PowerShell `ZipFile::ExtractToFile` archive verification) with `CARGO_INCREMENTAL=0`.

### Performance
- **Bit-exact Open-PDK startup.** Re-sealed `docs/status.{md,json,sha256}` and `docs/timings.json` on `v0.6.0` with 41/41 VACASK parity checks, 40/40 ngspice checks (peak error 0.0181 mV) and 60/60 thread parity checks (0 ULP). Added schema-versioned (`zams-spice-cards-v9`) `.lib` PSP/SKY130 disk caching, `$ZAMS_CACHE_DIR/qual` qualification cache fallback, single-pass SHA-256 verification (retaining lazy `v0.5.2` FNV-1a64 checkpoint compatibility), shared read-only `BSIM4model` in `bsim4_ecl_osdi.c`, and `HelixLu`/Jacobian/`DcScratch` bit-exact reuse. In a separate unsealed quiet-host check (`20` threads, `--tral off`), `b01_sar` preserved `0 ULP` byte-identical output (`fa878cc0…`) against `v0.5.2`.

### Fixed
- **Front-End, Solver & Analysis Regressions**: Fixed subcircuit parenthesized port tokens (`#493`), deferred mixed-language `.if` inactive `.include` handling and local Spectre `subckt` declarations, DSPF sensitivity branch labeling, comments, escaped dots, and ground self-shorts (`#487`), diode sidewall series-resistance (`RS`/`RSW`) `zams ledger` internal-row mapping (`#547`), 1D/2D `dcmatch` switch hysteresis continuation (`#542`), `tranmatch` startup adjoint sensitivity across inductive jumps and DC-offset ramps (`#543`), `acmatch --cmrr` paired LAPLACE rejection floors (`#540`), unchanged-BJT `*match` eligibility (`#538`), autonomous HB `m=` current-source sensitivity scaling (`#546`), `.meas DERIV AT` 1-ULP corner snapping (`#395`), and `fft` grid sizing and harmonic-folding fallback (`#442`, `#443`).

## [0.5.2] - 2026-12-17

### Added
- **Native Windows x64 (`x86_64-pc-windows-msvc`) Release & CI (`#568`)**: Added static-CRT (`+crt-static`) native Windows `x86_64` release archive packaging (`zams-v0.5.2-windows-x86_64.zip` with `SHA256SUMS`), `windows-latest` CI verification in Public CI (`test-windows`), `Windows-X64` support in `.github/actions/setup-zams/action.yml`, MSVC `/STACK:8388608` target-env detection in `crates/zams-cli/build.rs`, and Windows platform notes in `docs/limits.md` (pipe-mode Icarus `--sync sv`, Unix-only `--sync vpi`/`--tick 1fs`).
- **OSDI 0.5 & Multi-PDK Qualification Coverage**: Hardened OSDI `0.5` `accept`, descriptor strides (`360/368/400 B`), terminal collapse, correlated noise, and multithreaded evaluation (`0 ULP` `{1, 20}`-thread parity); expanded GF180MCU / BSIM3v3.3 binning, temperature, noise, and TR-1um regression coverage.
- **Co-Simulation Preview (Uncertified)**: Added early CLI preview support for `--config`, `--ie-report`, `-f` filelists, and automatic connect-module diagnostics ahead of the `v0.6.0` SPICE-top co-simulation milestone.

### Performance
- **Large-OSDI transients (`b01_sar`).** Modified Newton LU reuse and BSIM4 evaluation tuning reduced refactorizations from 149,112 to 97,019 and full LU factorizations from 2,081 to 1,204 on the 3,700-transistor SKY130 PEX SAR ADC with `--tral off`. The run preserved `0.0 LSB` code parity vs `ngspice-47` KLU (`19.88 ps` max edge delta) and `0 ULP` `{1, 20}`-thread determinism. Separately re-sealed the parity reports `docs/status.{md,json,sha256}`, `docs/timings.json`, and `docs/subsystems.{md,json,sha256}` on `v0.5.2`.

### Fixed
- **Solver, Front-End & Windows Portability**: Fixed transient Backward-Euler ramp LTE error estimation, `.if 0` view-swap evaluation ordering, ACMI `vsup=auto` rail canonicalization, solver homotopy/UIC/signed-zero edge cases, Spectre `.alter`/`.param`/statistics diagnostics, Windows Icarus `-grelative-include` forward-slash path handling and `-E -o` output handling, and cross-platform canonical/UNC path stripping for external tools.

## [0.5.1] - 2026-12-17

### Performance
- **DC sweeps and startup.** The 256-code SG13G2 Video DAC `.dc` sweep (`b02_s1_dac_dc`) matched across 1 and 20 threads (0 ULP). Enabled thin-LTO release builds, disk-cached OSDI qualification and transitive PDK card caching, subcircuit expansion memoization, `0 ULP` parallel spin-pool execution, sticky `HelixLu`, and LU numeric reuse.
- **Harmonic Balance Preconditioning**: Accelerated large-signal Harmonic Balance preconditioning and GMRES workspace reuse while preserving exact IEEE-754 `-0.0` and `{1, 20}`-thread determinism.

### Added
- **Opt-In Transient Acceleration CLI Flags (`zams sim`)**:
  - `--condense on|off` (default `off`): passive RC mesh and OSDI/BSIM4 internal-node Schur condensation. The `b02_s1_dac_carry` case matched at 1 and 20 threads (0 ULP) with `--condense on --tral off`.
  - `--step-ladder on|off` (default `off`): octave-quantized adaptive step ladder.
  - `--chord-depth 1..4` (default `1`): Newton tangent chord reuse depth.
  - `--tral-certify on|off` (default `off`): certified 3-tier `TRAL v2` residual and charge-defect verification, plus explicit `--restart` checkpoint parameter binding.
- **OSDI 0.5 Operating-Point Diagnostics**: Added `--op-info` diagnostics and fixed `zams op` native `mos1` OSDI instance indexing (`#544`, with thanks to `@Beehtrix` in `#567` for the mixed SPICE/Spectre regression test).

### Fixed
- **Correctness & Verification**: Fixed BSIM3/BSIM4 mixed-family `scale` consistency and bidirectional dotted release `version` translation (`3.2.4`, `4.8.3`), Verilog-AMS 32-bit integer arithmetic wrapping and safe division/modulo (plus OpenVAF round-trip verification suite), IEEE 1481 SPEF `*CAP` / `*D_NET` total capacitance validation and 1 MiB record cap, Spectre structural `if`/`.step`/`.control`/Monte Carlo correlation sampling and `-0.0` single-axis `LIST` preservation, TABLE `Q(V)` reversing-knee slope projection, MOS1 transient gate capacitance blending, and behavioral `I(V)` source-corner retention.

## [0.5.0] - 2026-12-16

### Added
- **Full Open-PDK Subsystem Verification (`docs/subsystems.md`)**: Added SHA-256-sealed simulation-to-simulation verification (`4/4` cases passing vs `ngspice-47` KLU with `0 ULP` `1T == 20T` determinism, not measured silicon) across two unmodified open PDKs:
  - **SkyWater SKY130 11-bit SAR ADC (`b01_sar`)**: 4 conversions (`1093..1487`, `0 LSB` code error, `17.66 ps` DV edge delta).
  - **IHP SG13G2 8-bit Video DAC (`b02_s1_dac_dc`, `b02_s1_dac_carry`)**: Full 256-code DC sweep (`0.112 nV` max code error, `2.32e-7 LSB` INL delta, `3.61e-7 LSB` DNL delta) and `127→128` major-carry transient (`0.605 mV` max metric delta).
  - **IHP SG13G2 SSTL-2 DDR-PHY (`b03_sstl2_eye`)**: Full 64-UI (`340 ns`) eye (`47.7 nV` center error, `7.67 fs` eye-width delta, `52.1 fs` crossing delta).
- **CLI `.tran ... UIC` Wire-Up**: Enabled `.tran ... UIC` in `zams sim` across SPICE and Spectre front ends with capacitor/inductor `ic=` charge conservation, strict fail-closed checkpoint state binding, and explicit diagnostics for unsupported analyses.
- **Re-Sealed Public Benchmark Provenance.** Re-sealed `docs/status.{md,json,sha256}` and `docs/timings.json` on `v0.5.0` with explicit release version, date, compiler, and host provenance. All 40 foundry circuits matched within 0.0182 mV and all 41 VACASK cases matched within 0.0309 mV. Verification included five adjoint `*match` checks and 60 bit-exact checks.
- **Release & Report Tooling**: Added deterministic SHA-256-sealed subsystem report generation (`scripts/generate_subsystems_report.py`), isolated SKY130 `.spiceinit` handling in `scripts/run_tier3_bench.py`, and fail-closed `docs-only` fast-path checks in `scripts/export_public.sh` and Public CI.

### Performance
- **Large-Scale Elaboration, Solver, PEX & Waveform Speedups**:
  - Markowitz minimum-degree pivoting for large rectangular jump systems (`linear::constrained_solution`), avoiding dense natural-order fill-in on high-degree hub nodes.
  - Large-OSDI DC solver acceleration: recursive OSDI-enabled DC leaf peeling, passive access-KCL retry, large-deck SCC skip, `RankPolicy::NonlinearNewton` for asymmetric MOSFET blocks, and improved Gmin continuation stepping.
  - Cleanroom throughput upgrades across scoped netlist elaboration, OSDI 2-phase dispatch, `XWF2`/LZ4 codec & slab buffers, TICER flat rows, SPEF/DSPF zero-`unsafe` interning, adjoint LU pooling, HB/Floquet/PAC/PSTB/LTI scratch reuse, and `EvalScratch` — with zero new production `unsafe` code and `0 ULP` `{1, 20}`-thread determinism.

### Fixed
- **Numerical & Front-End Correctness**: Fixed bounded IEEE-754 cancellation roundoff with stiff-island compensated net KCL conservation in `dc::dc_converged`, lazy unreduction of `dc_leaves`/`dc_contacts` during residual checks, Markowitz ghost-row retirement while preserving `2ε` unit differences near `2^50`, subcircuit formal port shadowing over `.GLOBAL` in template replay, `.endl` label compatibility, Spectre embedded inductor `ic=`, VAMS `$simparam`/`$mfactor` checks, and strict fail-closed rejection of untagged legacy checkpoints.

## [0.4.3] - 2026-12-15

### Added
- **OSDI 0.5 Compatibility Loader**: Added fail-closed OSDI 0.5 descriptor loading (360B/368B/400B byte-strided traversal), official 352B OSDI 0.4 descriptor support, and `MODULEFLAG_ABSTIME` purity enforcement in `zams-osdi`.
- **SPICE and PDK Compatibility**: Added `.options maxord=1|2`, `.option savecurrents`, SPICE3 Level-3 geometric diode parameters (`js`, `jsw`, `cj`, `cjsw`, `mj`, `mjsw`, `pb`, `php`, `tlev`, `tlevc`), bare quoted `include "..."` in SPICE libraries, and zero-valued/shorted parasitic capacitor handling (`c == 0.0`, `p == n`).
- **Verilog-AMS**: Added built-in `thermal` discipline, named `branch` preservation in OpenVAF `.va` emission, and hardened `generate for` / `slew()` / analog-event diagnostics.

### Performance
- **Front-End & Solver Acceleration**: Added subcircuit `.include` caching, post-evaluation model-card deduplication, shared immutable binned-model storage, sparse LU cross-stage pivot reuse, BTF-block AMD ordering, counting-sort CSC assembly, and zero-allocation DC/transient/AC scratch reuse preserving exact `{1, 20}`-thread bit-identical (`0 ULP`) determinism.

### Fixed
- **Correctness & Robustness**: Fixed transient `UIC` charge conservation in `zams-solve` across capacitive dividers, nonlinear/OSDI capacitors, series `0 V` ammeters, and ungrounded supernodes (CLI `.tran ... UIC` wire-up shipped later in `v0.5.0`); scoped `.func` expansion under `.if`/`.else`/`.subckt`/`.alter`/`.step`; fixed STB mismatch resistance sensitivity scaling, RFC 8259 JSON serialization for non-finite sensitivity nominals, probe-name unit normalization (`V(3V)` / `V (3V)`), and `TrialCircuit` current-source multiplier scaling on Monte Carlo DC sweeps.

## [0.4.2] - 2026-12-14

### Performance
- **Open-PDK Transient Acceleration**: Added compact serial LU elimination for small blocks, direct transient delta stamping, and mapped OSDI state swaps in `zams-solve`. The SKY130 `ring_vco` transient matched across 1 and 20 threads (0 ULP).

### Fixed
- **Solver & Device Accuracy**: Resolved 35 verified issues across BJT and current-source `m=` multiplier scaling, `.options gmin` handling on intrinsic junctions and switches (including `.options gmin=0` fallback), Spectre `mos1` body-bias gate charge and AC drain sensitivity, `WeakTie` residual-coupling and quiescent island checks, `hb --pnoise` ideal multiplier pruning, and cosim D2A release-ramp LTE control.
- **CLI, Spectre, SPICE & Verilog-AMS Front-End**: Hardened `stb` high-Q and gm-C phase-margin refinement, `.four` with `.ic`, SPEF private `*D_NET` and exact RC reduction, `pdk install`/`doctor` receipt verification, Spectre structural `if` and Monte Carlo branch-specific statistics rebinding, `dcmatch` swept current-source multiplier sensitivity, explicit `pacmag` scaling, nested tied conditional behavioral derivatives, and flat Verilog-AMS `ground` handling.

## [0.4.1] - 2026-12-14

### Fixed
- **Solver accuracy & linear algebra**: Hardened dense, sparse, and Schur/grounded-block rank verification; stabilized passive n-port transient discretization; improved floating-capacitor compensated KCL summation, startup LTE control, Q-table knee landing, Floquet Arnoldi breakdown restarts, QPHB DC-blocking invariance, and adjoint startup derivatives.
- **Transient, device & periodic fidelity**: Fixed built-in MOS1/BJT/diode temperature and channel-length modulation edge cases, `.ic` post-release interpolation, transmission-line (W/LTRA/T-line) transient parity, and `.options abstol` DC convergence.
- **CLI, SPICE/Spectre & Verilog-AMS**: Added full `.dc list` (uniform and reversing) sweep and `.meas` support, isolated `.step` source vs `.param` namespaces under deferred `.if`/`.include`, fixed IEEE 1481 SPEF `*DIVIDER` and dotted-pin extraction, hardened high-Q LTI phase unwrapping, fixed public Icarus `forall` post-transient check validation, improved Verilog-AMS `connectrules`/`connectmodule` elaboration, and unified human-facing `Zams` branding.
- **Test & release pipeline**: Added `[profile.dev]` `opt-level = 1`, parallelized `autonomous_pss` and `pdk_certification`, and split Public CI into parallel `lint`, `test`, and `release` jobs.

## [0.4.0] - 2026-12-13

The six Zams crates and the CLI shipped as `0.4.0`.

- **Open-PDK verification.** The 20 SG13G2 and 20 SKY130 circuits matched the reference within 0.0183 mV. All 60 determinism checks matched at 1 and 20 threads (0 ULP). Added live 3-way comparison against `VACASK 0.3.4` (`41/41` passed, `0` skipped, `≤ 0.0309 mV` peak difference).
- **Reproducible multi-run benchmark sealing.** `zams-bench` natively supports `--warmup` and `--repeats`, serializing per-run timings (`runs_ns`), median speedups, promotion gates, and tolerance disclosures directly into `docs/status.md`, `docs/status.json`, `docs/timings.json`, and `docs/status.sha256` with zero manual editing.
- **Linear solver soundness.** Hardened dense, sparse, star, and bordered factorizations with per-block two-sided MC64-equilibrated condition estimates, exhaustive rank-deficiency propagation, and accurate off-state MOSFET DC convergence.
- **Parser, Verilog-AMS, measurements, and co-simulation.** Resolved over a hundred reported edge cases across SPICE/Spectre netlist parsing, combined independent sources, `.meas` discontinuity handling, harmonic balance noise/load-pull, Verilog-AMS elaboration and connectmodule parameter typing, and multi-island co-simulation.
- **Branding.** Unified human-facing documentation, benchmark reports, GitHub Action metadata, and release titles to `Zams` while keeping CLI commands, crate names, JSON keys, and binary headers lowercase `zams`.

## [0.3.0] - 2026-12-12

The six Zams crates and the CLI shipped as `0.3.0`.

- **Circuit analysis.** Added `zams pz` pole-zero extraction, `hbmatch` harmonic mismatch projection, periodic and transient flicker noise, and conditional Spectre model selection.
- **Compact models.** Added `zams pdk install` and `zams pdk doctor` for SG13G2 and SKY130, migrating SKY130 BSIM4 4.8.3 to pure ECL-2.0 Berkeley sources with zero non-commercial dependencies.
- **Automation and compatibility.** Standardized `schema_version: 1` across CLI JSON outputs and added `v0.2.0` compatibility replay tests.
- **Accuracy and performance.** Added the 60-circuit unmodified Open-PDK certification corpus and SHA-256-sealed `zams-bench` public benchmark runner.
- **Distribution.** Added automated Linux `x86_64` and `aarch64` release packaging (`SHA256SUMS`), `setup-zams` GitHub Action, REUSE licensing metadata, and trust documentation.

## [0.2.0] - 2026-12-11

The six Zams crates and the CLI shipped as `0.2.0`. The standalone Icarus solver bridge stayed at `0.1.0` and used the `0.2.0` solver. See the [release scope](https://github.com/ds54e/zams/blob/33c3ec7b8997f28349b838d805af37b39a8b4d8f/README.md#release-scope) for maturity levels.

- **RF and periodic analysis.** Added two-tone and autonomous harmonic balance, two-tone PAC and PXF, phase noise and jitter readouts, load-pull and large-signal scattering sweeps, and modulated carrier envelopes with adaptive stepping.
- **Models and networks.** Added lossy modal transmission lines, typed Verilog-A Laplace filters, transient white noise, and solver APIs for flicker noise and finite pole-zero extraction.
- **Variation.** Added correlated corner sweeps and Monte Carlo for transient, AC, stability and co-simulation runs. Added DC, AC, transient and stability mismatch projections, including paired AC outputs.
- **Mixed-signal simulation.** Added event-driven exchange, adaptive sampling, save and restore, independent analog islands, bidirectional pads, supply domains, real-number ports and EEnet arrays. Added rail-relative and floating drivers, VPI synchronization down to 1 fs, VCD export and live and offline FST export.
- **Measurements.** Added ADC spectra and energy metrics, clock jitter, power rail measurements and setup and hold checks.

See the [analysis examples](docs/netlists.md) and the [co-simulation guide](docs/cosim.md) for inputs, commands and limits.

</details>
