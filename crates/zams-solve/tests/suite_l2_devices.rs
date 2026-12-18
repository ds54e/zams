//! Consolidated integration test suite `suite_l2_devices` (CI Stage 2).

#[allow(dead_code)]
#[path = "support/archived_deck.rs"]
mod archived_deck;
#[allow(dead_code)]
#[path = "support/geometry_probe.rs"]
mod geometry_probe;
#[allow(dead_code)]
#[path = "support/mock_mos.rs"]
mod mock_mos;
#[allow(dead_code)]
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;
#[allow(dead_code)]
#[path = "support/psp_chain.rs"]
mod psp_chain;

#[path = "suite_l2_devices/behavioral_resolution.rs"]
mod behavioral_resolution;
#[path = "suite_l2_devices/bin_selection.rs"]
mod bin_selection;
#[path = "suite_l2_devices/bipolar_osdi.rs"]
mod bipolar_osdi;
#[path = "suite_l2_devices/bjt_charge.rs"]
mod bjt_charge;
#[path = "suite_l2_devices/bjt_dc.rs"]
mod bjt_dc;
#[path = "suite_l2_devices/bjt_pnpmpa.rs"]
mod bjt_pnpmpa;
#[path = "suite_l2_devices/branin_tline.rs"]
mod branin_tline;
#[path = "suite_l2_devices/bsim_binning_temperature.rs"]
mod bsim_binning_temperature;
#[path = "suite_l2_devices/components.rs"]
mod components;
#[path = "suite_l2_devices/delay_tap.rs"]
mod delay_tap;
#[path = "suite_l2_devices/device_noise_hooks.rs"]
mod device_noise_hooks;
#[path = "suite_l2_devices/diode_capacitance.rs"]
mod diode_capacitance;
#[path = "suite_l2_devices/diode_rs_bv.rs"]
mod diode_rs_bv;
#[path = "suite_l2_devices/foundry_diode.rs"]
mod foundry_diode;
#[path = "suite_l2_devices/k3_ticer.rs"]
mod k3_ticer;
#[path = "suite_l2_devices/kt6_g0_profile.rs"]
mod kt6_g0_profile;
#[path = "suite_l2_devices/mos1.rs"]
mod mos1;
#[path = "suite_l2_devices/mtl_frequency.rs"]
mod mtl_frequency;
#[path = "suite_l2_devices/osdi_bypass.rs"]
mod osdi_bypass;
#[path = "suite_l2_devices/osdi_mismatch.rs"]
mod osdi_mismatch;
#[path = "suite_l2_devices/passive_line_edges.rs"]
mod passive_line_edges;
#[path = "suite_l2_devices/passive_nport.rs"]
mod passive_nport;
#[path = "suite_l2_devices/passive_psp103.rs"]
mod passive_psp103;
#[path = "suite_l2_devices/rf_ports.rs"]
mod rf_ports;
#[path = "suite_l2_devices/rlgc.rs"]
mod rlgc;
#[path = "suite_l2_devices/ticer_edges.rs"]
mod ticer_edges;
#[path = "suite_l2_devices/tline_edges.rs"]
mod tline_edges;
#[path = "suite_l2_devices/x4_white_noise.rs"]
mod x4_white_noise;
