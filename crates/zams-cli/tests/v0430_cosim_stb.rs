//! A real SV peer changes the load of a buffered three-pole feedback amplifier.
#[path = "support/wave_a.rs"]
mod wave_a;

use std::f64::consts::TAU;
use wave_a::{
    installed,
    json::{self, Json},
    Bench,
};
use zams_solve::Complex64;

// The AC source injects 1 mA. At DC the loop is unexcited in both modes,
// so the only way to distinguish the gains is to retain the switched stamp.
const DECK: &str = "Digitally trimmed amplifier
Vdd vdd 0 1
Rbias code 0 1meg
Cpad code 0 50f
.model trim sw(ron=500 roff=1e12 vt=0.5 vh=0.1)
Sload p 0 code 0 trim
Iref 0 p dc 0 ac 1m
Vprobe p n 0
Rp p 0 1k
Rn n 0 1k
Gx 0 x n 0 1m
Rx x 0 1k
Cx x 0 1p
Gy 0 y x 0 1m
Ry y 0 1k
Cy y 0 1p
Gz 0 z y 0 1m
Rz z 0 1k
Cz z 0 1p
Greturn p 0 z 0 8m
.tran 50p 20n
.stb Vprobe dec 16 1meg 10g
.ac dec 10 1meg 10g
.end
";

const MAP: &str = r#"{"schema_version":3,"structure":{
"settings":{"vdd":"vdd","tr_ps":40,"rhi":50,"rlo":50},"sample_ps":100,
"ports":{"d2a":[{"port":"trim","node":"code"}]}}}"#;

const DUT: &str = "`timescale 1ps/1fs
module dut(output reg trim);
initial begin trim = 0; #10000 trim = 1; end
endmodule
";

fn bench() -> Bench {
    let b = Bench::new();
    b.put("d.sp", DECK);
    b.put("dut.sv", DUT);
    b.put("map.json", MAP);
    b
}

fn run(b: &Bench, args: &[&str], code: i32) -> String {
    let args = [
        &[
            "cosim",
            "d.sp",
            "dut.sv",
            "--connect",
            "map.json",
            "--top",
            "dut",
            "--digital-backend",
            "icarus",
            "--json",
        ][..],
        args,
    ]
    .concat();
    String::from_utf8(b.run(&args, code).stdout).unwrap()
}

fn deterministic(b: &Bench, args: &[&str], code: i32) -> Json {
    let trial = |n| run(b, &[args, &["--threads", n]].concat(), code);
    let serial = trial("1");
    assert_eq!(serial, trial("4"));
    json::parse(&serial)
}

fn snapshots<'a>(doc: &'a Json, key: &str) -> &'a [Json] {
    doc["summary"][key]["snapshots"].array()
}

fn near(value: f64, expected: f64, tol: f64) {
    assert!(
        (value - expected).abs() < tol,
        "got {value}, expected {expected} within {tol}"
    );
}

fn gain(got: f64, expected: f64) {
    near(20. * (got / expected).log10(), 0., 1e-4);
}

fn verify_mode(ac: &Json, stb: &Json, high: bool) {
    let g = 2e-3 + if high { 1. / 500. } else { 1e-12 };
    let a: f64 = 8e-3 / g;
    let wc = (a.powf(2. / 3.) - 1.).sqrt();
    for snap in [ac, stb] {
        assert_eq!(snap["d2a"]["trim"].string(), if high { "1" } else { "0" });
        assert!(matches!(snap["settled"], Json::True));
        assert_eq!(snap["status"].string(), "PASS");
    }
    let table = &stb["stb"];
    assert_eq!(table["rhp_poles"].number(), 0.);
    assert!(matches!(table["stable"], Json::True));
    near(
        table["unity_gain_hz"].number() / (wc / (TAU * 1e-9)),
        1.,
        1e-7,
    );
    near(
        table["phase_margin_deg"].number(),
        180. - 3. * wc.atan().to_degrees(),
        1e-3,
    );
    near(
        table["phase_crossing_hz"].number() / (3f64.sqrt() / (TAU * 1e-9)),
        1.,
        1e-7,
    );
    near(
        table["gain_margin_db"].number(),
        20. * (8. / a).log10(),
        1e-4,
    );

    // T = (8 mS / g) / (1 + s ns)^3. V(p) = 1 mA / (g * (1 + T)).
    let loop_gain = |hz: f64| {
        let p = Complex64::new(1., TAU * hz * 1e-9);
        Complex64::new(a, 0.) / (p * p * p)
    };
    assert_eq!(table["rows"].array().len(), 65);
    for (column, margin) in [(5, "phase_margin_deg"), (7, "gain_margin_db")] {
        let rows: Vec<_> = table["rows"]
            .array()
            .iter()
            .filter(|row| !matches!(row.array()[column], Json::Null))
            .collect();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].at(column + 1), table[margin].number());
    }
    for row in table["rows"].array() {
        let hz = row.at(0);
        gain(row.at(3), loop_gain(hz).abs());
        near(row.at(4), -3. * (TAU * hz * 1e-9).atan().to_degrees(), 1e-3);
    }
    let rows = ac["ac"]["rows"].array();
    assert_eq!(rows.len(), 41);
    for row in rows {
        let h = Complex64::new(1e-3 / g, 0.) / (Complex64::new(1., 0.) + loop_gain(row.at(0)));
        gain(row.at(1), h.abs());
        near(row.at(2), h.im.atan2(h.re).to_degrees(), 1e-3);
    }
}

#[test]
fn peer_preemption_and_both_settled_modes_match_closed_form() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    for mode in ["event", "sampled"] {
        let doc = deterministic(
            &b,
            &[
                "--mode",
                mode,
                "--no-wave",
                "--probe",
                "v(p),d(trim)",
                "--actimes",
                "4n,17n",
                "--stbtimes",
                "4n,17n",
            ],
            0,
        );
        assert_eq!(doc["status"].string(), "PASS");
        if mode == "event" {
            // The drive at 10 ns preempts the reservation for the second snapshot.
            // Only 0, 4, 10, 17 and 20 ns are public exchanges.
            assert_eq!(doc["summary"]["ipc_exchanges"].number(), 5.);
            assert!(doc["summary"]["wasted_steps"].number() > 0.);
            assert!(doc["summary"]["rollback_count"].number() > 2.);
        }
        let ac = snapshots(&doc, "actimes");
        let stb = snapshots(&doc, "stbtimes");
        assert_eq!((ac.len(), stb.len()), (2, 2));
        for (i, t) in [4e-9, 17e-9].into_iter().enumerate() {
            assert_eq!(ac[i]["time_s"].number(), t);
            assert_eq!(stb[i]["time_s"].number(), t);
            verify_mode(&ac[i], &stb[i], i == 1);
        }
        for key in ["unity_gain_hz", "phase_margin_deg"] {
            assert_ne!(stb[0]["stb"][key].number(), stb[1]["stb"][key].number());
        }
    }
}

#[test]
fn edge_slew_and_later_recovery_share_one_gate_and_preserve_recordings() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    let doc = deterministic(
        &b,
        &[
            "--probe",
            "v(p)",
            "--actimes",
            "10n,10020p,17n",
            "--stbtimes",
            "10n,10020p,17n",
        ],
        5,
    );
    assert_eq!(doc["status"].string(), "INCONCLUSIVE");
    assert_eq!(doc["checks"].array().len(), 6);
    let ac = snapshots(&doc, "actimes");
    let stb = snapshots(&doc, "stbtimes");
    for i in 0..2 {
        for snap in [&ac[i], &stb[i]] {
            assert_eq!(snap["d2a"]["trim"].string(), "1");
            assert!(matches!(snap["settled"], Json::False));
            assert_eq!(snap["status"].string(), "INCONCLUSIVE");
            assert_eq!(snap["reason_code"].string(), "ACTIMES_UNSETTLED");
            assert!(matches!(snap["settlement"]["bridge_slewing"], Json::True));
        }
        assert!(matches!(ac[i]["ac"], Json::Null));
        assert!(matches!(stb[i]["stb"], Json::Null));
    }
    assert!(ac[1]["settlement"]["dv"].number() > 0.01);
    verify_mode(&ac[2], &stb[2], true);
    assert!(!b.read("cosim.xwf2").is_empty());
    assert!(!b.read("cosim.events").is_empty());
}

#[test]
fn an_asymmetric_bridge_uses_the_active_driver_ramp() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "map.json",
        &MAP.replace(r#""tr_ps":40"#, r#""trise_ps":40,"tfall_ps":5000"#),
    );
    // At 3 ns the initial pull-down conductance still changes at zero bias.
    // At 13 ns the much faster rising edge has long since completed.
    let doc = deterministic(&b, &["--no-wave", "--stbtimes", "3n,8n,13n"], 5);
    let s = snapshots(&doc, "stbtimes");
    assert_eq!(s[0]["settlement"]["dv"].number(), 0.);
    assert!(matches!(s[0]["settlement"]["bridge_slewing"], Json::True));
    assert!(matches!(s[0]["stb"], Json::Null));
    assert_eq!(s[1]["status"].string(), "PASS");
    assert_eq!(s[2]["status"].string(), "PASS");
    assert!(matches!(s[2]["settlement"]["bridge_slewing"], Json::False));
}

#[test]
fn hidden_growing_mode_fails_despite_positive_margins_and_an_earlier_slew() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    // In low mode a 2 mS shunt stabilizes an isolated negative conductance.
    // The high code disconnects it. The probe cannot see the resulting RHP pole.
    b.put(
        "d.sp",
        &DECK.replace(
            ".tran",
            "Sguard h 0 vdd code trim\nGneg h 0 0 h 1m\nCh h 0 1p\n.tran",
        ),
    );
    let doc = deterministic(&b, &["--no-wave", "--stbtimes", "4n,10n,17n"], 1);
    let s = snapshots(&doc, "stbtimes");
    assert_eq!(doc["status"].string(), "FAIL");
    assert_eq!(s[0]["status"].string(), "PASS");
    assert_eq!(s[0]["stb"]["rhp_poles"].number(), 0.);
    assert_eq!(s[1]["status"].string(), "INCONCLUSIVE");
    assert_eq!(s[2]["reason_code"].string(), "STBTIMES_UNSTABLE");
    assert_eq!(s[2]["status"].string(), "FAIL");
    assert!(matches!(s[2]["stb"]["stable"], Json::False));
    assert_eq!(s[2]["stb"]["rhp_poles"].number(), 1.);
    assert!(s[2]["stb"]["phase_margin_deg"].number() > 0.);
}

#[test]
fn dc_recapture_alone_cannot_certify_a_resistive_ramp() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "d.sp",
        &DECK.replace(".tran", "Vramp a 0 pwl(0 0 5n 1)\nRramp a 0 1k\n.tran"),
    );
    let doc = deterministic(
        &b,
        &["--no-wave", "--actimes", "2500p,8n", "--probe", "v(p,a)"],
        5,
    );
    let s = snapshots(&doc, "actimes");
    assert!(matches!(s[0]["settled"], Json::False));
    assert!(matches!(s[0]["settlement"]["bridge_slewing"], Json::False));
    assert!(s[0]["settlement"]["dv"].number() > 1e-3);
    assert!(s[0]["settlement"]["equilibrium_distance"].number() < 1e-9);
    assert!(matches!(s[0]["ac"], Json::Null));
    assert!(matches!(s[1]["settled"], Json::True));
    assert_eq!(s[1]["ac"]["columns"].array()[1].string(), "mag(v(p,a))");
}

#[test]
fn reject_invalid_probes_ranges_and_nonexchange_times_before_simulation() {
    let b = bench();
    for spec in ["-1p", "1n,1n", "2n,1n", "2.5p", "20001p"] {
        let doc = run(&b, &["--no-wave", "--stbtimes", spec], 3);
        assert!(doc.contains("ACTIMES_INVALID_RANGE"), "{doc}");
    }
    let doc = run(&b, &["--mode", "sampled", "--stbtimes", "101p"], 3);
    assert!(doc.contains("ACTIMES_INVALID_RANGE"), "{doc}");
    for name in ["Vmissing", "Vdd"] {
        b.put(
            "d.sp",
            &DECK.replace(".stb Vprobe", &format!(".stb {name}")),
        );
        let doc = run(&b, &["--stbtimes", "4n", "--no-wave"], 3);
        assert!(doc.contains("STBTIMES_INVALID_PROBE"), "{doc}");
        assert!(!doc.contains("phase_margin_deg"));
    }
}

#[test]
fn independent_schedules_and_plain_cosim_keep_their_own_outputs() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    let plain = run(
        &b,
        &["--no-wave", "--threads", "4", "--probe", "d(trim)"],
        0,
    );
    assert!(!plain.contains("stbtimes") && !plain.contains("actimes"));
    let plain = json::parse(&plain);
    assert_eq!(plain["provenance"]["threads"].number(), 4.);
    assert_eq!(plain["status"].string(), "COMPLETED");
    let doc = deterministic(
        &b,
        &[
            "--no-wave",
            "--actimes",
            "4n,20n",
            "--probe",
            "v(p),d(trim)",
            "--stbtimes",
            "7n,20n",
        ],
        0,
    );
    let ac = snapshots(&doc, "actimes");
    let stb = snapshots(&doc, "stbtimes");
    assert_eq!((ac.len(), stb.len()), (2, 2));
    assert_eq!(ac[0]["tick"].number(), 4000.);
    assert_eq!(stb[0]["tick"].number(), 7000.);
    assert_eq!(ac[1]["tick"].number(), 20000.);
    assert_eq!(
        doc["summary"]["event_log_hash"].string(),
        plain["summary"]["event_log_hash"].string()
    );
    verify_mode(&ac[1], &stb[1], true);
}

#[test]
fn held_norton_dac_stamp_changes_the_closed_loop_even_at_zero_bias() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put("d.sp", &DECK.replace("Sload p 0 code 0 trim", ""));
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module dut(output reg trim, output [63:0] g, j);
initial begin trim = 0; #10000 trim = 1; end
assign g = trim ? $realtobits(0.002) : $realtobits(1e-12);
assign j = $realtobits(0.0);
endmodule
",
    );
    b.put(
        "map.json",
        &MAP.replace(
            r#""ports":{"d2a""#,
            r#""ports":{"d2a_real":[{"node":"p","g_port":"g","j_port":"j"}],"d2a""#,
        ),
    );
    let doc = deterministic(
        &b,
        &[
            "--no-wave",
            "--probe",
            "v(p),r(g)",
            "--actimes",
            "4n,17n",
            "--stbtimes",
            "4n,17n",
        ],
        0,
    );
    for i in 0..2 {
        let ac = &snapshots(&doc, "actimes")[i];
        let stb = &snapshots(&doc, "stbtimes")[i];
        for snap in [ac, stb] {
            assert_eq!(snap["d2a_real"]["r(g)"].number(), [1e-12, 0.002][i]);
            assert_eq!(snap["d2a_real"]["r(j)"].number(), 0.);
        }
        verify_mode(ac, stb, i == 1);
    }
}

#[test]
fn coincident_power_ac_and_stb_requests_count_each_seal_once() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "d.sp",
        &DECK.replace(
            "Vdd vdd",
            ".param cosim_power_vdd__v_off=0.4 cosim_power_vdd__v_on=0.8 cosim_power_vdd__v_rec=0.65 cosim_power_vdd__max_brownouts=0\nVdd vdd",
        ),
    );
    b.put(
        "map.json",
        &MAP.replace(
            r#""schema_version":3"#,
            r#""schema_version":4,"power_domains":[{"rail":"vdd"}]"#,
        )
        .replace(
            r#""ports":"#,
            r#""snapshots":[{"t":4e-9,"probes":["vdd"]},{"t":17e-9,"probes":["vdd"]}],"ports":"#,
        ),
    );
    for (mode, count) in [("event", 5), ("sampled", 201)] {
        let doc = deterministic(
            &b,
            &[
                "--mode",
                mode,
                "--no-wave",
                "--probe",
                "v(p)",
                "--actimes",
                "4n,17n",
                "--stbtimes",
                "4n,17n",
            ],
            0,
        );
        let checks = doc["checks"].array();
        assert_eq!(checks.len(), 6);
        let power = checks
            .iter()
            .find(|c| c["kind"].string() == "power_state")
            .unwrap();
        assert_eq!(
            power["reason"].string(),
            format!("expect ON, {count} samples")
        );
        assert_eq!(doc["status"].string(), "PASS");
    }
}

#[test]
fn rail_guards_and_frozen_sweeps_share_the_isolation_dwell_deadline() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "d.sp",
        &DECK.replace(
            "Vdd vdd",
            ".param cosim_power_vdd__v_off=0.4 cosim_power_vdd__v_on=0.8\nRiso en 0 1meg\nVdd vdd",
        ),
    );
    b.put(
        "dut.sv",
        "module dut(output wire trim, iso); assign trim = 0; assign iso = 1; endmodule\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":4,"power_domains":[{"rail":"vdd","hysteresis_v":0.05,
        "isolation":[{"port":"trim","iso_en":"iso","clamp":1,"dwell_fs":5000000}]}],
        "structure":{"settings":{"vdd":"vdd","tr_ps":40,"rhi":50,"rlo":50},"sample_ps":10000,
        "ports":{"d2a":[{"port":"trim","node":"code"},{"port":"iso","node":"en"}]}}}"#,
    );
    // Both snapshots precede the first grid sample. The clamp must switch
    // at 5 ns between them, even though neither RTL output changes.
    let doc = deterministic(
        &b,
        &[
            "--mode",
            "event",
            "--no-wave",
            "--probe",
            "v(p)",
            "--actimes",
            "4n,8n",
            "--stbtimes",
            "4n,8n",
        ],
        0,
    );
    let ac = snapshots(&doc, "actimes");
    let stb = snapshots(&doc, "stbtimes");
    verify_mode(&ac[0], &stb[0], false);
    verify_mode(&ac[1], &stb[1], true);
}

#[test]
fn dc_power_network_roundoff_is_not_a_slewing_branch() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "d.sp",
        "Decoupled rail with large pre-cancellation KCL terms
Vdd vdd 0 1
Rbias code 0 1meg
Vrail rail 0 DC 12 AC 1
Rrail rail a 10m
Lrail a load 1n
Crail load 0 100u
RL load 0 100
.tran 10n 50u
.ac lin 1 1k 1k
.end
",
    );
    let doc = deterministic(
        &b,
        &["--no-wave", "--probe", "v(load)", "--actimes", "50u"],
        0,
    );
    let s = &snapshots(&doc, "actimes")[0];
    assert!(matches!(s["settled"], Json::True));
    assert_eq!(s["settlement"]["di"].number(), 0.);
    assert_eq!(s["ac"]["rows"].array().len(), 1);
}

#[test]
fn sub_ps_deadlines_and_an_incomplete_stb_band_fail_closed() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "d.sp",
        &DECK.replace(
            ".stb Vprobe dec 16 1meg 10g",
            ".stb Vprobe dec 16 1meg 10meg",
        ),
    );
    let doc = deterministic(
        &b,
        &[
            "--no-wave",
            "--tick",
            "100fs",
            "--probe",
            "v(p)",
            "--actimes",
            "4000.1p",
            "--stbtimes",
            "4000.1p",
        ],
        5,
    );
    let ac = &snapshots(&doc, "actimes")[0];
    assert_eq!(ac["tick"].number(), 40001.);
    assert_eq!(ac["status"].string(), "PASS");
    let stb = &snapshots(&doc, "stbtimes")[0];
    assert_eq!(stb["tick"].number(), 40001.);
    assert!(matches!(stb["settled"], Json::True));
    assert_eq!(stb["status"].string(), "INCONCLUSIVE");
    assert_eq!(stb["reason_code"].string(), "STBTIMES_UNRESOLVED");
    assert!(matches!(stb["stb"]["stable"], Json::Null));
    assert!(matches!(stb["stb"]["phase_margin_deg"], Json::Null));
}

#[test]
fn issue_1569_trap_ringing_at_a_resting_mos_stage() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "d.sp",
        "common-source stage, 0.1 V input step at 1 ns, then constant
.model nm nmos vto=0.7 kp=100u lambda=0.02 cj=1e-3 cjsw=2e-10 cgdo=2e-10
Vdd vdd 0 3
Vin in 0 pulse(1 1.1 1n 0.5n 0.5n 1 2) ac 1
RL vdd d 10k
M1 d in 0 0 nm w=10u l=1u ad=10p as=10p pd=20u ps=20u
CL d 0 50f
Rq code 0 1meg
.tran 0.1n 400n
.ac dec 1 1meg 1meg
.end
",
    );
    for times in ["200n", "50n,100n,200n,390n"] {
        let doc = deterministic(&b, &["--no-wave", "--probe", "v(d)", "--actimes", times], 0);
        let rows = snapshots(&doc, "actimes");
        assert_eq!(rows.len(), times.split(',').count());
        for s in rows {
            assert_eq!(s["reason_code"].string(), "PASS");
            assert_eq!(s["settlement"]["di"].number(), 0.);
            gain(s["ac"]["rows"].array()[0].at(1), 4.10748058);
        }
    }
}
