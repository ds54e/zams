//! Circuit construction, device models and transient waveforms.
//!
//! For paired benchmarks, copy the individual module to the reference
//! checkout's tests directory as a standalone target. Child processes use
//! two exact filters to match either the standalone name or its path here.

mod v0490_bridge_window_turbo;
mod v0490_ccc_vx_turbo;
mod v0490_chord_depth_checkpoint_turbo;
mod v0490_circuit_factors_terminal_turbo;
mod v0490_circuit_fork_guard_turbo;
mod v0490_circuit_probe_turbo;
mod v0490_device_bjt_diode_turbo;
mod v0490_device_mos1_jfet_turbo;
mod v0490_device_tabulated_components_turbo;
mod v0490_netlist_spectre_mos1_turbo;
mod v0490_netlist_turbo;
mod v0490_noise_capacitance_energy_turbo;
mod v0490_osdi_scatter_turbo;
mod v0490_sens_dcmismatch_aging_turbo;
mod v0490_surrogate_turbo;
mod v0490_tline_turbo;
mod v0490_waveform_tral_turbo;
