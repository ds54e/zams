#![allow(clippy::duplicate_mod, clippy::duplicated_attributes, dead_code)]
//! Consolidated integration test suite `suite_l11_v017_v022` (CI Overhaul).

#[path = "support/result.rs"]
mod result;
#[path = "suite_l11_v017_v022/v0170_dogfood_v0160_cli.rs"]
mod v0170_dogfood_v0160_cli;

#[path = "suite_l11_v017_v022/v0170_dogfood_v0160_solve.rs"]
mod v0170_dogfood_v0160_solve;

#[path = "suite_l11_v017_v022/v017_control_vm.rs"]
mod v017_control_vm;

#[path = "suite_l11_v017_v022/v017_op_xschem.rs"]
mod v017_op_xschem;

#[path = "suite_l11_v017_v022/v017_pdk_frontend.rs"]
mod v017_pdk_frontend;

#[path = "suite_l11_v017_v022/v0180_dogfood_cli11.rs"]
mod v0180_dogfood_cli11;

#[path = "suite_l11_v017_v022/v018_pex_spef_oracle.rs"]
mod v018_pex_spef_oracle;

#[path = "suite_l11_v017_v022/v018_ticer_bw_warn.rs"]
mod v018_ticer_bw_warn;

#[path = "suite_l11_v017_v022/v0190_dogfood_cosim13.rs"]
mod v0190_dogfood_cosim13;

#[path = "suite_l11_v017_v022/v0190_dogfood_solve15.rs"]
mod v0190_dogfood_solve15;

#[path = "suite_l11_v017_v022/v0190_m48_trim.rs"]
mod v0190_m48_trim;

#[path = "suite_l11_v017_v022/v019_campaign_e2e.rs"]
mod v019_campaign_e2e;

#[path = "suite_l11_v017_v022/v019_campaign_ledger.rs"]
mod v019_campaign_ledger;

#[path = "suite_l11_v017_v022/v019_campaign_rank.rs"]
mod v019_campaign_rank;

#[path = "suite_l11_v017_v022/v0200_dogfood_v0190_fixes.rs"]
mod v0200_dogfood_v0190_fixes;

#[path = "suite_l11_v017_v022/v020_driven_hb_stability.rs"]
mod v020_driven_hb_stability;

#[path = "suite_l11_v017_v022/v0210_dogfood_and_trust_gates.rs"]
mod v0210_dogfood_and_trust_gates;

#[path = "suite_l11_v017_v022/v021_commercial_dialects.rs"]
mod v021_commercial_dialects;

#[path = "suite_l11_v017_v022/v0221_pdk_jfet_npy_interop.rs"]
mod v0221_pdk_jfet_npy_interop;

#[path = "suite_l11_v017_v022/v022_osdi05.rs"]
mod v022_osdi05;

#[path = "suite_l11_v017_v022/v022_real_ams_macros.rs"]
mod v022_real_ams_macros;

#[path = "suite_l11_v017_v022/v022_unified_cli_json_exits.rs"]
mod v022_unified_cli_json_exits;
