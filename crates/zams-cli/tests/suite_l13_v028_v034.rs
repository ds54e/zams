#![allow(clippy::duplicate_mod, clippy::duplicated_attributes, dead_code)]
//! Consolidated integration test suite `suite_l13_v028_v034` (CI Overhaul).

#[path = "support/oracle.rs"]
mod oracle;
#[path = "support/result.rs"]
mod result;

#[path = "suite_l13_v028_v034/flight_record.rs"]
mod flight_record;

#[path = "suite_l13_v028_v034/v0280_exit_contract.rs"]
mod v0280_exit_contract;

#[path = "suite_l13_v028_v034/v0280_hidden_power.rs"]
mod v0280_hidden_power;

#[path = "suite_l13_v028_v034/v0280_macro_leakage.rs"]
mod v0280_macro_leakage;

#[path = "suite_l13_v028_v034/v0280_seq_energy_split.rs"]
mod v0280_seq_energy_split;

#[path = "suite_l13_v028_v034/v0280_sta_roundtrip.rs"]
mod v0280_sta_roundtrip;

#[path = "suite_l13_v028_v034/v0290_autostop_mc.rs"]
mod v0290_autostop_mc;

#[path = "suite_l13_v028_v034/v0290_pygmid_mat_xf_pz.rs"]
mod v0290_pygmid_mat_xf_pz;

#[path = "suite_l13_v028_v034/v0290_wcc_wcd_blame.rs"]
mod v0290_wcc_wcd_blame;

#[path = "suite_l13_v028_v034/v0300_all_osdi_trannoise.rs"]
mod v0300_all_osdi_trannoise;

#[path = "suite_l13_v028_v034/v0300_chopper_pnoise.rs"]
mod v0300_chopper_pnoise;

#[path = "suite_l13_v028_v034/v0300_tdnoise_comparator_pll.rs"]
mod v0300_tdnoise_comparator_pll;

#[path = "suite_l13_v028_v034/v0300_wave_fft_linearity.rs"]
mod v0300_wave_fft_linearity;

#[path = "suite_l13_v028_v034/v030_char_liberty_ibis.rs"]
mod v030_char_liberty_ibis;

#[path = "suite_l13_v028_v034/v0310_fra_pmic.rs"]
mod v0310_fra_pmic;

#[path = "suite_l13_v028_v034/v031_thermal_emir.rs"]
mod v031_thermal_emir;

#[path = "suite_l13_v028_v034/v033_eenet_svrnm.rs"]
mod v033_eenet_svrnm;

#[path = "suite_l13_v028_v034/v0340_check_si_unit.rs"]
mod v0340_check_si_unit;

#[path = "suite_l13_v028_v034/v034_highsigma_aging.rs"]
mod v034_highsigma_aging;

#[path = "suite_l13_v028_v034/v0350_cli_studies.rs"]
mod v0350_cli_studies;

#[path = "suite_l13_v028_v034/v0350_error_bars_mapv4.rs"]
mod v0350_error_bars_mapv4;

#[path = "suite_l13_v028_v034/v0351_study_equiv_kernel.rs"]
mod v0351_study_equiv_kernel;

#[path = "suite_l13_v028_v034/v0370_center_core.rs"]
mod v0370_center_core;

#[path = "suite_l13_v028_v034/v0370_bounded_io.rs"]
mod v0370_bounded_io;
