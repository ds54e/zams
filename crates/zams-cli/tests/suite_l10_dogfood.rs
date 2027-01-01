#![allow(clippy::duplicate_mod, clippy::duplicated_attributes, dead_code)]
//! Consolidated integration test suite `suite_l10_dogfood` (CI Overhaul).

#[path = "support/result.rs"]
mod result;
#[path = "suite_l10_dogfood/v0161_dogfood_analysis_cosim.rs"]
mod v0161_dogfood_analysis_cosim;

#[path = "suite_l10_dogfood/v0161_dogfood_frontend_mx.rs"]
mod v0161_dogfood_frontend_mx;

#[path = "suite_l10_dogfood/v0161_dogfood_r2_cosim_meas.rs"]
mod v0161_dogfood_r2_cosim_meas;

#[path = "suite_l10_dogfood/v0161_dogfood_r2_rf_wave.rs"]
mod v0161_dogfood_r2_rf_wave;

#[path = "suite_l10_dogfood/v0161_dogfood_r2_spectre_spice.rs"]
mod v0161_dogfood_r2_spectre_spice;

#[path = "suite_l10_dogfood/v0161_dogfood_r3_claude_models_params.rs"]
mod v0161_dogfood_r3_claude_models_params;

#[path = "suite_l10_dogfood/v0161_dogfood_r3_dc_tran_ac.rs"]
mod v0161_dogfood_r3_dc_tran_ac;

#[path = "suite_l10_dogfood/v0161_dogfood_r3_spef_dspf_cosim.rs"]
mod v0161_dogfood_r3_spef_dspf_cosim;

#[path = "suite_l10_dogfood/v0161_dogfood_r4_claude_subckt_alter.rs"]
mod v0161_dogfood_r4_claude_subckt_alter;

#[path = "suite_l10_dogfood/v0161_dogfood_r4_gemini_wave_cosim.rs"]
mod v0161_dogfood_r4_gemini_wave_cosim;

#[path = "suite_l10_dogfood/v0161_dogfood_r4_gpt_ac_tf.rs"]
mod v0161_dogfood_r4_gpt_ac_tf;

#[path = "suite_l10_dogfood/v0161_dogfood_r5_claude_mos1_spectre_meas.rs"]
mod v0161_dogfood_r5_claude_mos1_spectre_meas;

#[path = "suite_l10_dogfood/v0161_dogfood_r5_gemini_wave_check_why.rs"]
mod v0161_dogfood_r5_gemini_wave_check_why;

#[path = "suite_l10_dogfood/v0161_dogfood_r5_gpt_mc_rf.rs"]
mod v0161_dogfood_r5_gpt_mc_rf;

#[path = "suite_l10_dogfood/v0161_dogfood_r6_gpt_pvt_sens_check.rs"]
mod v0161_dogfood_r6_gpt_pvt_sens_check;
