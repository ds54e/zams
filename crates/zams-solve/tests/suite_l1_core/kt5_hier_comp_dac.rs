#[allow(unused_imports)]
use crate::osdi_dir;
use osdi_dir::osdi_dir;
use std::path::PathBuf;
use zams_solve::*;

#[allow(unused_imports)]
use crate::json;
use json::Json;

fn kt5_dir() -> PathBuf {
    osdi_dir().join("oracle/kt5")
}

fn kt5_golden() -> Json {
    json::parse(&std::fs::read_to_string(kt5_dir().join("golden/kt5_comp_tran.json")).unwrap())
}

fn rise_crossing(v0: f64, v1: f64, t0: f64, t1: f64, thresh: f64) -> Option<f64> {
    if v0 < thresh && v1 >= thresh {
        Some(t0 + (t1 - t0) * (thresh - v0) / (v1 - v0))
    } else {
        None
    }
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn kt5_strongarm_comparator_sensitivity_matches_ngspice() {
    let g = kt5_golden();
    let base_src = std::fs::read_to_string(kt5_dir().join("kt5_comp_sensitivity.sp")).unwrap();
    for entry in g["comparator_sensitivity"].array() {
        let case = entry["case"].string();
        let vip = entry["vip_v"].number();
        let vin = entry["vin_v"].number();
        let expected_bit = entry["expected_bit"].number() as i32;
        let expected_outp = entry["outp_1p5ns_v"].number();
        let expected_outn = entry["outn_1p5ns_v"].number();
        let expected_resolve_ps = entry["t_resolve_ps"].number();

        let src = base_src
            .replace("Vvip vip 0 DC 0.600000", &format!("Vvip vip 0 DC {vip:.9}"))
            .replace("Vvin vin 0 DC 0.599500", &format!("Vvin vin 0 DC {vin:.9}"));
        let d = parse_spice_str(&src, Some(&kt5_dir())).unwrap();
        let stop = d.tran.unwrap().1;
        for method in [Method::SpiceTrap, Method::TrBdf2] {
            let mut cfg = d.transient_config().unwrap();
            cfg.method = method;
            let mut s =
                Simulator::new(unsafe { d.build_circuit() }.unwrap(), cfg, vec![], true).unwrap();
            let clk = s.circuit.node("clk").unwrap();
            let outp = s.circuit.node("outp").unwrap();
            let outn = s.circuit.node("outn").unwrap();
            let mut t_clk_rise = None;
            let mut t_out_rise = None;
            let mut v_outp_1p5 = None;
            let mut v_outn_1p5 = None;
            while s.time < stop {
                let (step, _) = s.step(stop).unwrap();
                let h = step.end - step.start;
                if t_clk_rise.is_none() {
                    t_clk_rise = rise_crossing(
                        step.first[clk.0],
                        step.last[clk.0],
                        step.start,
                        step.end,
                        0.6,
                    );
                }
                if t_out_rise.is_none() {
                    let target = if expected_bit == 1 { outp } else { outn };
                    t_out_rise = rise_crossing(
                        step.first[target.0],
                        step.last[target.0],
                        step.start,
                        step.end,
                        0.6,
                    );
                }
                if v_outp_1p5.is_none() && step.start <= 1.5e-9 && 1.5e-9 <= step.end {
                    let u = (1.5e-9 - step.start) / h;
                    v_outp_1p5 = Some(step.node_at(outp, u));
                    v_outn_1p5 = Some(step.node_at(outn, u));
                }
            }
            let outp_v = v_outp_1p5.unwrap();
            let outn_v = v_outn_1p5.unwrap();
            let bit = i32::from(outp_v > 0.6);
            let t_resolve_ps = (t_out_rise.unwrap() - t_clk_rise.unwrap()) * 1e12;
            let err_p = (outp_v - expected_outp).abs();
            let err_n = (outn_v - expected_outn).abs();
            let err_t = (t_resolve_ps - expected_resolve_ps).abs();
            println!(
                "kt5_comp {case} {method:?}: bit={bit} outp={outp_v:.6}V (err={err_p:.3e}V) outn={outn_v:.6}V (err={err_n:.3e}V) t_resolve={t_resolve_ps:.3}ps (ref={expected_resolve_ps:.3}ps, err={err_t:.3}ps)"
            );
            assert_eq!(bit, expected_bit, "{case} {method:?} wrong bit");
            assert!(err_p <= 2e-3, "{case} {method:?} outp err {err_p}");
            assert!(err_n <= 2e-3, "{case} {method:?} outn err {err_n}");
            assert!(err_t <= 25.0, "{case} {method:?} t_resolve err {err_t} ps");
        }
    }
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn kt5_hierarchical_psp103_sar10_afe_matches_ngspice_golden() {
    let g = kt5_golden();
    let d = parse_spice_file(kt5_dir().join("kt5_psp103_comp_dac.sp")).unwrap();
    let stop = d.tran.unwrap().1;
    let cfg = d.transient_config().unwrap();
    let start = std::time::Instant::now();
    let mut s = Simulator::new(unsafe { d.build_circuit() }.unwrap(), cfg, vec![], true).unwrap();
    let clk = s.circuit.node("clk").unwrap();
    let v_sh = s.circuit.node("v_sh").unwrap();
    let vdac = s.circuit.node("vdac").unwrap();
    let cmp_out = s.circuit.node("cmp_out").unwrap();
    let cmp_outn = s.circuit.node("cmp_outn").unwrap();

    let wf = &g["sar10_afe_4conv"]["waveform_reltol_1e4"];
    let times = wf["time_s"].array();
    let mut idx = 0usize;
    let mut max_vsh_err = 0.0_f64;
    let mut max_vdac_err = 0.0_f64;
    let mut max_cmp_out_err = 0.0_f64;
    let mut max_cmp_outn_err = 0.0_f64;

    let convs = g["sar10_afe_4conv"]["conversions"].array();
    let mut slot_pre_vsh = [0.0_f64; 4];
    let mut slot_pre_vdac = [0.0_f64; 4];
    let mut slot_eval_outp = [0.0_f64; 4];
    let mut slot_eval_outn = [0.0_f64; 4];
    let mut slot_clk_rise = [None::<f64>; 4];
    let mut slot_out_rise = [None::<f64>; 4];
    let pre_times = [16.9e-9, 36.9e-9, 56.9e-9, 76.9e-9];
    let eval_times = [18.5e-9, 38.5e-9, 58.5e-9, 78.5e-9];

    while s.time < stop {
        let (step, _) = s.step(stop).unwrap();
        let h = step.end - step.start;
        while idx < times.len() && wf["time_s"].at(idx) <= step.end {
            let u = ((wf["time_s"].at(idx) - step.start) / h).clamp(0.0, 1.0);
            max_vsh_err = max_vsh_err.max((step.node_at(v_sh, u) - wf["v_sh_v"].at(idx)).abs());
            max_vdac_err = max_vdac_err.max((step.node_at(vdac, u) - wf["v_dac_v"].at(idx)).abs());
            max_cmp_out_err =
                max_cmp_out_err.max((step.node_at(cmp_out, u) - wf["v_cmp_out_v"].at(idx)).abs());
            max_cmp_outn_err = max_cmp_outn_err
                .max((step.node_at(cmp_outn, u) - wf["v_cmp_outn_v"].at(idx)).abs());
            idx += 1;
        }
        for slot in 0..4 {
            let t0 = (slot as f64) * 20e-9;
            let t1 = t0 + 20e-9;
            if step.start <= pre_times[slot] && pre_times[slot] <= step.end {
                let u = (pre_times[slot] - step.start) / h;
                slot_pre_vsh[slot] = step.node_at(v_sh, u);
                slot_pre_vdac[slot] = step.node_at(vdac, u);
            }
            if step.start <= eval_times[slot] && eval_times[slot] <= step.end {
                let u = (eval_times[slot] - step.start) / h;
                slot_eval_outp[slot] = step.node_at(cmp_out, u);
                slot_eval_outn[slot] = step.node_at(cmp_outn, u);
            }
            if step.end >= t0 && step.start <= t1 {
                if slot_clk_rise[slot].is_none() {
                    slot_clk_rise[slot] = rise_crossing(
                        step.first[clk.0],
                        step.last[clk.0],
                        step.start,
                        step.end,
                        0.6,
                    );
                }
                if slot_out_rise[slot].is_none() && step.start >= t0 + 16.5e-9 {
                    let expected_bit = convs[slot]["expected_bit"].number() as i32;
                    let target = if expected_bit == 1 { cmp_out } else { cmp_outn };
                    slot_out_rise[slot] = rise_crossing(
                        step.first[target.0],
                        step.last[target.0],
                        step.start,
                        step.end,
                        0.6,
                    );
                }
            }
        }
    }
    let wall = start.elapsed().as_secs_f64();
    println!(
        "kt5_sar10_afe 80ns wall={wall:.3}s samples={idx}/{} acc={} rej={} max_err: v_sh={max_vsh_err:.3e}V v_dac={max_vdac_err:.3e}V cmp_out={max_cmp_out_err:.3e}V cmp_outn={max_cmp_outn_err:.3e}V",
        times.len(),
        s.stats.accepted,
        s.stats.rejected
    );
    assert_eq!(idx, times.len());
    for (slot, c) in convs.iter().enumerate() {
        let expected_bit = c["expected_bit"].number() as i32;
        let measured_bit = i32::from(slot_eval_outp[slot] > 0.6);
        let pre_vsh_err = (slot_pre_vsh[slot] - c["v_sh_pre_clk_v"].number()).abs();
        let pre_vdac_err = (slot_pre_vdac[slot] - c["v_dac_pre_clk_v"].number()).abs();
        let outp_err = (slot_eval_outp[slot] - c["cmp_out_eval_v"].number()).abs();
        let outn_err = (slot_eval_outn[slot] - c["cmp_outn_eval_v"].number()).abs();
        let t_resolve_ps = (slot_out_rise[slot].unwrap() - slot_clk_rise[slot].unwrap()) * 1e12;
        let t_err_ps = (t_resolve_ps - c["t_resolve_ps"].number()).abs();
        println!(
            "  slot {slot}: bit={measured_bit} (exp={expected_bit}) pre_vsh_err={pre_vsh_err:.3e}V pre_vdac_err={pre_vdac_err:.3e}V outp_err={outp_err:.3e}V outn_err={outn_err:.3e}V t_resolve={t_resolve_ps:.2}ps (err={t_err_ps:.2}ps)"
        );
        assert_eq!(measured_bit, expected_bit, "slot {slot} decision mismatch");
        assert!(pre_vsh_err <= 2e-3, "slot {slot} pre_vsh_err {pre_vsh_err}");
        assert!(
            pre_vdac_err <= 2e-3,
            "slot {slot} pre_vdac_err {pre_vdac_err}"
        );
        assert!(outp_err <= 2e-3, "slot {slot} outp_err {outp_err}");
        assert!(outn_err <= 2e-3, "slot {slot} outn_err {outn_err}");
        assert!(t_err_ps <= 2.0, "slot {slot} t_resolve err {t_err_ps} ps");
    }
    assert!(max_vsh_err <= 2e-3, "max_vsh_err {max_vsh_err}");
    assert!(max_vdac_err <= 2e-3, "max_vdac_err {max_vdac_err}");
    // On the regenerative latch edge (~30 V/ns), ngspice-47's own reltol=1e-4 vs 5e-5
    // shift is stability_reltol_1e4_vs_5e5.max_cmp_out_diff_v (11.44 mV); verify our
    // full-waveform latch edge stays strictly within ngspice-47's own stability band.
    let ngspice_latch_band =
        g["sar10_afe_4conv"]["stability_reltol_1e4_vs_5e5"]["max_cmp_out_diff_v"].number();
    assert!(
        max_cmp_out_err <= ngspice_latch_band,
        "max_cmp_out_err {max_cmp_out_err} > ngspice stability {ngspice_latch_band}"
    );
    assert!(
        max_cmp_outn_err <= ngspice_latch_band,
        "max_cmp_outn_err {max_cmp_outn_err} > ngspice stability {ngspice_latch_band}"
    );
}
