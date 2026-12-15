# Zams subsystem benchmarks

Comparisons against ngspice-47 KLU are simulation-to-simulation, not measured silicon.

## Full subsystems

Zams produced identical output hashes with 1 and 20 threads for every case.

| Subsystem | Case | Analysis | Zams results | ngspice-47 comparison |
| --- | --- | --- | --- | --- |
| SAR ADC | `b01_sar` | Transient | `conversions` 4, `min_code` 1093, `max_code` 1487 | Passed |
| Video DAC carry | `b02_s1_dac_carry` | Transient | `step_v` 0.000484379, `overshoot_v` 0.0250918, `undershoot_v` 0.0651174 | Passed |
| Video DAC sweep | `b02_s1_dac_dc` | DC | `code_count` 256, `lsb_v` 0.000484364, `max_abs_inl_lsb` 0.0236384, `max_abs_dnl_lsb` 0.000444967 | Passed |
| SSTL-2 eye | `b03_sstl2_eye` | Transient | `eye_height_v` 1.15624, `eye_width_s` 4.97212e-09 | Passed |

## Verification

See the [JSON report](subsystems.json) for numerical results and input hashes. Run `sha256sum -c docs/subsystems.sha256` from the repository root to verify both files.

Regenerate with `python3 scripts/generate_subsystems_report.py` followed by the verified summary filenames.
