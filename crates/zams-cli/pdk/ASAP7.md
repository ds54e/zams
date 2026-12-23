# Predictive ASAP7

ASAP7 is **predictive, not silicon-correlated**. Stage a trusted offline
bundle with the paths and byte hashes in `crates/zams-cli/pdk/asap7.sha256`.
Place the [PDK](https://github.com/The-OpenROAD-Project/asap7_pdk_r1p7/tree/58d72c9d291e186a77468586ab0c43d8a21eda6a)
in `asap7/` and dwarning’s Verilog-A model collection at commit
`bae7b09f6c423cad8564a220151d894619e30d1b` in `pdk_models/` so that
`pdk_models/code/bsimcmg/vacode/` contains the pinned equations.
A single nested checkout under `pdk_models/` also works. Supply `bin/openvaf-r` or the prebuilt
`osdi/bsimcmg.osdi` with its verified SHA-256 sidecar. Retain all upstream licenses.

```sh
zams pdk install asap7 --from /path/to/bundle
```

Select `.lib asap7 tt`, `.lib asap7 ss` or `.lib asap7 ff`. For example,
`M1 out in 0 0 nmos_rvt l=20n nfin=3 w=81n` uses three fins per finger.
Width is optional and must match 27 nm per fin. The kit requires integral
positive fin counts. Generic CMG allows positive real counts without CDL width.
The HSPICE cards specify version 107. The pinned VA equations are 111.2.1.
The loader labels ASAP7 cards as predictive even without a version or legacy
settings. Predictive rows are excluded from Real-Silicon totals and trigger
evidence. For version 107 the loader reports any legacy settings it omits
when the descriptor lacks them (coremod=0, capmod=0, nseg=5 and etaqm=0.54).
A version field alone cannot identify a prebuilt library's equations.

Level 72 selects bsimcmg_va and level 73 selects hisimhv_va.
Use descriptor cards for bsimimg, asmhemt and mvsg_cmc. The CLI probes
library initialization in a child and requires a completion line for the same
digest before loading it in the parent. Only load trusted code. The probe
does not sandbox later callbacks. For CMG and IMG
the pinned VA signs flicker density by drain direction. Qualification checks
noise in forward operation and checks charge and current in both directions.
A requested negative PSD remains an error.

## Live model limits

These results apply to the tested OpenVAF builds of the pinned Verilog-A sources above. The [CMC matrix](#cmc-regression-matrix) also runs analytic fixtures to check the interface.

- **HiSIM_HV 2.51** (DSO SHA-256 prefix `6ad6f0dd42d4`). Level 73 routes to `hisimhv_va` with ports `d g s b sub temp`. The library fails qualification before simulation. At 300.15 K with the default four connections, `COSUBNODE=0` shorts the private substrate and temperature ports together at zero bias. The first probe uses D = 50 mV and G = 25 mV. The gate-charge derivative at row 1, column 1 is 9.10 fF in the stamp versus 12.75 fF by centered differences over steps from 10 nV to 1 mV. The discrepancy also occurs at D = 0.75 V and G = 1 V with S and B grounded. No high-voltage sweep is needed to reproduce it.
- **MVSG 3.2.0** (DSO SHA-256 prefix `c1946949c0d4`). With `trapselect=1`, the unused drain and gate trap network has empty DC rows including `dtrapin2`. With `trapselect=2`, the unused `tr` and `tr1` rows are empty. Zams reports the selector and affected node in `QualificationFailed`. With trapping disabled, a 1 mK thermal perturbation resolves the cold current derivative at −40 °C. The derivative acceptance limits and relative charge-conservation tolerance of 1e-9 are unchanged.

## CMC regression matrix

Run `cargo test --offline --locked -p zams-cli --test v032_finfet_gan_osdi`
for analytic fixtures and the full 150-case interface check. For live models
run the following command with a directory containing bsimcmg.osdi,
bsimimg.osdi, asmhemt.osdi, mvsg.osdi and hisimhv.osdi.

```sh
python3 scripts/cmc_qa.py --models /path/to/osdi --references /path/to/cmc
```

Each reference is a case-ID CSV such as `bsimcmg_00.csv`. Use published
CMC data sampled on the `scripts/cmc_qa.py` fixture grid. DC and transient
columns are `source_value,v(d)` and `time_s,v(d)`. AC uses
`frequency_hz,real(v(d)),imag(v(d))`. Noise uses
`frequency_hz,output_psd,input_psd`. Each sample must agree within
0.5% of the reference magnitude plus 1 nV for DC and transient, 1 pV for
AC or 1e-30 V²/Hz for noise. Missing tables yield inconclusive results
(exit 5). Execution or comparison errors take precedence (exit 1).
Mock checks never count as CMC passes. Unsupported family switches are
identified in the case output. The analytic device exercises the complete
switch matrix independently of the switches available in each VA release.
