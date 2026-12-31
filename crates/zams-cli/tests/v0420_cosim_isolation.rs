//! Exercise the real transport in both directions. The RTL never reads the
//! rail, so neither the clamp nor a downstream X can originate in the DUT.
#[path = "cosim/verilator.rs"]
mod verilator;
#[path = "support/wave_a.rs"]
mod wave_a;
#[path = "support/xezim.rs"]
mod xezim;

use wave_a::{
    installed,
    json::{self, Json},
    Bench,
};

const DECK: &str = r#"Switchable source with always-on pad drivers
.param cosim_power_vdd__v_off=0.4 cosim_power_vdd__v_on=0.8
Vdd vdd 0 pwl(0 1 3p 1 3.8p 0 7p 0 7.8p 1 12p 1)
Ven en 0 pwl(0 0 1p 0 1.8p 1 8p 1 8.8p 0 12p 0)
Va data 0 pwl(0 1 4p 1 4.8p 0 12p 0)
R1 q 0 10k
R2 echo 0 10k
R3 aux 0 10k
.tran 1p 12p
.end
"#;

const DUT: &str = r#"`timescale 1ps/1fs
module dut(input wire a, iso, output wire q, echo, aux);
assign q = 1'b1;
assign aux = 1'b0;
assign echo = a;
endmodule
"#;

const MAP: &str = r#"{"schema_version":4,"power_domains":[{"rail":"vdd","four_state":true,
"isolation":[{"port":"q","iso_en":"iso","clamp":0,"dwell_fs":1000},
             {"port":"aux","iso_en":"iso","clamp":1,"dwell_fs":1000},
             {"port":"a","iso_en":"iso","clamp":"latch","dwell_fs":1000}]}],
"structure":{"settings":{"vdd":1,"tr_ps":0},"sample_ps":1,"ports":{
"a2d":[{"port":"a","node":"data"},{"port":"iso","node":"en"}],
"d2a":[{"port":"q","node":"q"},{"port":"echo","node":"echo"},{"port":"aux","node":"aux"}]},
"snapshots":[{"t":6e-12,"probes":["q","echo","aux","vdd"]}]}}"#;

fn crossings(entries: &str) -> String {
    let (head, rest) = MAP.split_once(r#""isolation":["#).unwrap();
    let (_, tail) = rest.split_once("]}]").unwrap();
    format!(r#"{head}"isolation":[{entries}]}}]{tail}"#)
}

fn bench() -> Bench {
    let b = Bench::new();
    b.put("d.sp", DECK);
    b.put("dut.sv", DUT);
    b.put("map.json", MAP);
    b
}

fn run(b: &Bench, backend: &str, mode: &str, flags: &[&str], code: i32) -> String {
    let mut cmd = std::process::Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.current_dir(&b.0).args([
        "cosim",
        "d.sp",
        "dut.sv",
        "--top",
        "dut",
        "--connect",
        "map.json",
        "--mode",
        mode,
        "--json",
    ]);
    if backend == "legacy" {
        cmd.args(["--sv-backend", "cmd", "--sv-bin", "./must-not-run"]);
    } else {
        cmd.args(["--digital-backend", backend]);
        match backend {
            "xezim" => {
                cmd.arg("--digital-bin").arg(xezim::binary().unwrap());
            }
            "cmd" => {
                cmd.args(["--digital-bin", "./must-not-run"]);
            }
            "verilator" => verilator::configure(&mut cmd),
            _ => {}
        }
    }
    let out = cmd.args(flags).output().unwrap();
    assert_eq!(out.status.code(), Some(code), "{cmd:?}: {out:?}");
    String::from_utf8(out.stdout).unwrap()
}

fn check<'a>(doc: &'a Json, kind: &str, name: &str) -> &'a Json {
    doc["checks"]
        .array()
        .iter()
        .find(|c| c["kind"].string() == kind && c["name"].string() == name)
        .unwrap_or_else(|| panic!("missing {kind}[{name}] in {doc:?}"))
}

fn transitions(b: &Bench, port: &str) -> Vec<(u64, char)> {
    String::from_utf8(b.read("cosim.events"))
        .unwrap()
        .lines()
        .filter_map(|line| {
            let mut fields = line.split('\t');
            let at = fields.next()?.split('.').next()?;
            let _dir = fields.next()?;
            if fields.next()? != port {
                return None;
            }
            Some((at.parse().unwrap(), fields.next()?.chars().next()?))
        })
        .collect()
}

fn recordings(b: &Bench) -> (Vec<u8>, Vec<u8>) {
    (b.read("cosim.events"), b.read("cosim.zwf"))
}

#[test]
fn an_explicit_cell_always_requires_four_state_transport() {
    use zams_cli::map_v4::{
        check_backend_capabilities, parse_schema, Capabilities, Clamp,
        REASON_BACKEND_LACKS_4STATE_POWER,
    };
    let domain = parse_schema(r#"{"schema_version":4,"power_domains":[{"rail":"vdd","isolation":[{"port":"q","iso_en":"iso","clamp":"latch","dwell_fs":125}]}]}"#).unwrap();
    let cell = &domain.power_domains[0].crossings[0];
    assert_eq!(cell.clamp, Some(Clamp::Latch));
    assert_eq!(cell.dwell_fs, 125);
    let mut caps = Capabilities::default();
    assert_eq!(
        check_backend_capabilities(&domain, &caps),
        Some(REASON_BACKEND_LACKS_4STATE_POWER)
    );
    caps.four_state_power = true;
    assert_eq!(check_backend_capabilities(&domain, &caps), None);
}

#[test]
fn clamp_zero_one_and_latch_change_physical_pads_and_the_hdl_reply() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    let doc = json::parse(&run(&b, "icarus", "sampled", &[], 0));
    for name in ["q", "a", "aux"] {
        let cell = check(&doc, "isolation", name);
        assert_eq!(cell["status"].string(), "PASS");
        assert_eq!(cell["value"].number(), 7.);
    }
    let m = &doc["runs"].array()[0]["results"];
    assert!(m["v(q)@6e-12"].number().abs() < 1e-6);
    assert!(m["v(aux)@6e-12"].number() > 0.9);
    assert!(m["v(echo)@6e-12"].number() > 0.9);
    assert_eq!(transitions(&b, "q"), [(0, '1'), (3, '0'), (10, '1')]);
    assert_eq!(transitions(&b, "aux"), [(0, '0'), (3, '1'), (10, '0')]);
    for name in ["a", "echo"] {
        assert_eq!(transitions(&b, name), [(0, '1'), (10, '0')]);
    }
    let (head, rest) = MAP.split_once(r#""isolation":["#).unwrap();
    let (_, tail) = rest.split_once("]}]").unwrap();
    b.put("map.json", &format!(r#"{head}"isolation":"iso"}}]{tail}"#));
    b.put("d.sp",&DECK.replace("Vdd ", ".param cosim_power_vdd__clamp_q=0 cosim_power_vdd__clamp_aux=1\n.param cosim_power_vdd__clamp_a=2 cosim_power_vdd__iso_dwell_fs=1000\nVdd "));
    let first = recordings(&b);
    run(&b, "icarus", "sampled", &[], 0);
    assert_eq!(first, recordings(&b));
}

#[test]
fn unisolated_off_corrupts_a_constant_drive_and_reaches_the_hdl_input() {
    let xezim = xezim::binary().is_some();
    let mut reference = None;
    for (backend, available) in [("icarus", installed("iverilog")), ("xezim", xezim)] {
        if !available {
            continue;
        }
        let b = bench();
        b.put("map.json", &crossings(r#"{"port":"q"},{"port":"a"}"#));
        let doc = json::parse(&run(&b, backend, "sampled", &[], 1));
        for name in ["q", "a"] {
            let cell = check(&doc, "isolation", name);
            assert_eq!(cell["status"].string(), "FAIL");
            assert!(cell["reason"].string().contains("missing isolation"));
            assert_eq!(cell["t_s"].number(), 4e-12);
        }
        assert_eq!(transitions(&b, "q"), [(0, '1'), (4, 'x'), (8, '1')]);
        for name in ["a", "echo"] {
            assert_eq!(transitions(&b, name), [(0, '1'), (4, 'x'), (8, '0')]);
        }
        let trace = recordings(&b);
        if let Some(first) = &reference {
            assert_eq!(&trace, first);
        } else {
            reference = Some(trace);
        }
    }
}

#[test]
fn rail_schmitt_margin_and_dwell_reject_in_band_bounce_and_short_excursions() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put("dut.sv", "module dut; endmodule\n");
    b.put("map.json",r#"{"schema_version":4,"power_domains":[{"rail":"vdd","hysteresis_v":0.05}],"structure":{"sample_ps":1,"ports":{}}}"#);
    b.put(
        "d.sp",
        r#"Hysteresis
.param cosim_power_vdd__v_off=0.4 cosim_power_vdd__v_on=0.8 cosim_power_vdd__dwell_fs=1000
Vdd vdd 0 pwl(0 1 1p 1 2p 0.38 3p 0.38 4p 0.3 5p 0.6 6p 0.42
+ 7p 0.3 8p 0.3 9p 0.82 10p 0.82 11p 0.95 12p 0.6 13p 0.95 14p 0.95 15p 0.6)
.tran 1p 15p
.end
"#,
    );
    for mode in ["sampled", "event"] {
        let doc = json::parse(&run(&b, "icarus", mode, &["--no-wave"], 0));
        let brownout = check(&doc, "brownout", "vdd");
        assert_eq!(brownout["value"].number(), 1.);
        assert_eq!(brownout["t_s"].number(), 8e-12);
        assert_eq!(check(&doc, "power_state", "vdd")["t_s"].number(), 14e-12);
    }
}

#[test]
fn event_guards_catch_and_qualify_a_quiet_dip_between_grid_points() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "map.json",
        &crossings(r#"{"port":"q"}"#).replace(r#""sample_ps":1"#, r#""sample_ps":5"#),
    );
    let dip = DECK.replace("3.8p 0 7p 0 7.8p", "3.81p 0 4p 0 4.81p");
    b.put("d.sp", &dip);
    let args = ["--tick", "10fs"];
    let doc = json::parse(&run(&b, "icarus", "event", &args, 1));
    assert_eq!(check(&doc, "brownout", "vdd")["value"].number(), 1.);
    assert_eq!(transitions(&b, "q"), [(0, '1'), (349, 'x'), (465, '1')]);
    // The below-v_off portion lasts less than a ps. The enable protects
    // initial qualification, then stays low through the rejected glitch.
    b.put(
        "map.json",
        &crossings(r#"{"port":"q","iso_en":"iso","clamp":1}"#)
            .replace(r#""sample_ps":1"#, r#""sample_ps":5"#),
    );
    b.put(
        "d.sp",
        &dip.replace("Vdd ", ".param cosim_power_vdd__dwell_fs=1000\nVdd ")
            .replace("0 0 1p 0 1.8p 1 8p 1 8.8p 0", "0 1 2p 1 2.8p 0"),
    );
    let doc = json::parse(&run(&b, "icarus", "event", &args, 0));
    assert_eq!(check(&doc, "power_state", "vdd")["t_s"].number(), 1e-12);
    assert_eq!(check(&doc, "brownout", "vdd")["value"].number(), 0.);
    assert_eq!(transitions(&b, "q"), [(0, '1')]);
}

#[test]
fn active_input_recovery_drains_replayed_crossings_before_the_next_open() {
    // At 4.65 ps the receiver has changed but is still masked until the
    // rising supply edge. The echo changes at the resulting DRIVE.
    for (peer, available) in [
        ("icarus", installed("iverilog")),
        ("xezim", xezim::binary().is_some()),
    ] {
        if !available {
            continue;
        }
        let b = bench();
        b.put(
            "d.sp",
            &DECK.replace("3.8p 0 7p 0 7.8p", "3.81p 0 4p 0 4.81p"),
        );
        b.put("map.json", &crossings(r#"{"port":"q"},{"port":"a"}"#));
        let cold = json::parse(&run(
            &b,
            peer,
            "event",
            &[
                "--tick",
                "10fs",
                "--sync",
                "sv",
                "--save-at",
                "4ps",
                "--save-state",
                "cut",
            ],
            1,
        ));
        let bytes = recordings(&b);
        for port in ["a", "echo"] {
            assert_eq!(transitions(&b, port), [(0, '1'), (349, 'x'), (465, '0')]);
        }
        let replay = json::parse(&run(
            &b,
            peer,
            "event",
            &["--tick", "10fs", "--sync", "sv", "--restart", "cut"],
            1,
        ));
        compare_result(&cold, &replay);
        assert_eq!(recordings(&b), bytes);
        #[cfg(unix)]
        {
            run(&b, peer, "event", &["--tick", "1fs", "--sync", "vpi"], 1);
            assert_eq!(transitions(&b, "a"), transitions(&b, "echo"));
            assert_eq!(
                transitions(&b, "echo")
                    .iter()
                    .map(|p| p.1)
                    .collect::<Vec<_>>(),
                ['1', 'x', '0']
            );
        }
    }
}

#[test]
fn a_host_enable_qualifies_on_the_first_visible_tick_and_drives_both_directions() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "map.json",
        &MAP.replace(r#""sample_ps":1"#, r#""sample_ps":5"#)
            .replace(
                r#",{"port":"iso","node":"en"}]"#,
                r#"],"host":[{"port":"iso","width":1,"init":"0"}]"#,
            )
            .replace(r#""dwell_fs":1000"#, r#""dwell_fs":125"#),
    );
    b.put("host.dtl", "#zams.dtl/1 tick_fs=10\n260 iso 1\n900 iso 0\n");
    run(
        &b,
        "icarus",
        "event",
        &["--tick", "10fs", "--branch-stim", "host.dtl"],
        0,
    );
    assert_eq!(transitions(&b, "q"), [(0, '1'), (273, '0'), (913, '1')]);
    assert_eq!(transitions(&b, "echo"), [(0, '1'), (913, '0')]);
    let sampled = run(&b, "icarus", "sampled", &[], 3);
    assert!(sampled.contains("align with an exchange"), "{sampled}");
}

#[test]
fn off_preserves_a_valid_clamp_and_corrupts_even_a_floating_crossing() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put("d.sp", &DECK.replace("0 1 3p 1 3.8p 0", "0 0 3p 0 3.8p 0"));
    b.put(
        "dut.sv",
        &DUT.replace("q = 1'b1", "q = 1'bz")
            .replace("aux = 1'b0", "aux = 1'b1"),
    );
    b.put(
        "map.json",
        &crossings(r#"{"port":"q","iso_en":"aux","clamp":0}"#),
    );
    run(&b, "icarus", "sampled", &[], 0);
    assert_eq!(transitions(&b, "q"), [(0, '0')]);
    b.put("map.json", &crossings(r#"{"port":"q"}"#));
    let doc = json::parse(&run(&b, "icarus", "sampled", &[], 1));
    let cell = check(&doc, "isolation", "q");
    assert_eq!(cell["t_s"].number(), 0.);
    assert!(cell["reason"].string().contains("q=z -> x during Off"));
    assert_eq!(transitions(&b, "q"), [(0, 'x'), (8, 'z')]);
}

#[test]
fn late_or_glitching_enable_cannot_erase_the_first_exposure() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "map.json",
        &crossings(r#"{"port":"q","iso_en":"iso","clamp":0,"dwell_fs":1000}"#).replace(
            r#""structure":"#,
            r#""report":{"report_only":true},"structure":"#,
        ),
    );
    // Staying powered down is intentional here. The terminal ON check
    // is informational, while the independent isolation check still binds.
    b.put(
        "d.sp",
        &DECK
            .replace("7p 0 7.8p 1 12p 1", "12p 0")
            .replace("8p 1 8.8p 0 12p 0", "12p 1"),
    );
    let clamped = json::parse(&run(&b, "icarus", "sampled", &[], 0));
    assert_eq!(
        check(&clamped, "power_state", "vdd")["status"].string(),
        "FAIL"
    );
    assert_eq!(check(&clamped, "isolation", "q")["status"].string(), "PASS");
    assert_eq!(transitions(&b, "q"), [(0, '1'), (3, '0')]);

    // A one-sample assertion at 2 ps is cancelled, then isolation is late.
    // Once clamped, a one-sample low glitch cannot expose the input.
    b.put(
        "d.sp",
        &DECK.replace(
            "1.8p 1 8p 1",
            "1.8p 1 2.8p 0 3.8p 1 5p 1 5.8p 0 6.8p 1 8p 1",
        ),
    );
    let doc = json::parse(&run(&b, "icarus", "sampled", &[], 1));
    let cell = check(&doc, "isolation", "q");
    assert_eq!(cell["t_s"].number(), 4e-12);
    assert!(matches!(cell["binding"], Json::True));
    assert!(cell["reason"].string().contains("inactive iso_en"));
    assert_eq!(
        transitions(&b, "q"),
        [(0, '1'), (4, 'x'), (5, '0'), (10, '1')]
    );
}

#[test]
fn floating_controls_and_uninitialized_latches_never_pass() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "map.json",
        &crossings(r#"{"port":"q","iso_en":"aux","clamp":1}"#),
    );
    for level in ["x", "z"] {
        b.put(
            "dut.sv",
            &DUT.replace("aux = 1'b0", &format!("aux = iso ? 1'b{level} : 1'b1")),
        );
        let doc = json::parse(&run(&b, "icarus", "sampled", &[], 5));
        let cell = check(&doc, "isolation", "q");
        assert_eq!(cell["status"].string(), "INCONCLUSIVE");
        assert!(cell["reason"].string().contains(&format!("aux={level}")));
        assert_eq!(transitions(&b, "q"), [(0, '1'), (2, 'x'), (9, '1')]);
    }
    b.put(
        "map.json",
        &crossings(r#"{"port":"q","iso_en":"aux","clamp":"latch"}"#),
    );
    b.put("dut.sv", &DUT.replace("aux = 1'b0", "aux = 1'b1"));
    let doc = json::parse(&run(&b, "icarus", "sampled", &[], 5));
    assert!(check(&doc, "isolation", "q")["reason"]
        .string()
        .contains("latch"));
    assert_eq!(transitions(&b, "q"), [(0, 'x')]);

    b.put(
        "dut.sv",
        &DUT.replace("q = 1'b1", "q = 1'bz")
            .replace("aux = 1'b0", "aux = iso"),
    );
    let doc = json::parse(&run(&b, "icarus", "sampled", &[], 5));
    assert_eq!(check(&doc, "isolation", "q")["t_s"].number(), 2e-12);
    assert_eq!(transitions(&b, "q"), [(0, 'z'), (2, 'x'), (9, 'z')]);
}

#[test]
fn masked_and_opaque_peers_must_prove_the_requested_slots() {
    let b = bench();
    for backend in ["legacy", "cmd"] {
        let doc = run(&b, backend, "sampled", &[], 3);
        assert!(doc.contains("BACKEND_LACKS_4STATE_POWER"), "{doc}");
        assert!(!b.0.join("cosim.zwf").exists());
    }
    if installed("iverilog") {
        for dut in [
            DUT.replace("input wire", "input bit"),
            DUT.replace("output wire", "output bit"),
        ] {
            b.put("dut.sv", &dut);
            let doc = run(&b, "icarus", "sampled", &[], 3);
            assert!(doc.contains("four-state scalar"), "{doc}");
        }
    }
    if !verilator::available() {
        return;
    }
    b.put("dut.sv", DUT);
    let doc = run(&b, "verilator", "sampled", &[], 3);
    assert!(doc.contains("drive_bval"), "{doc}");
    b.put("map.json", &crossings(r#"{"port":"a"}"#));
    let doc = run(&b, "verilator", "sampled", &[], 3);
    assert!(doc.contains("sense_bval"), "{doc}");
    let adapted = DUT.replace(
        "endmodule",
        r#"assign zams_dpi::sense_four_state = '1;
assign zams_dpi::drive_bval = {1'b0,zams_dpi::sense_bval[0],1'b0};
endmodule"#,
    );
    for bypass in [
        adapted.replace("= '1;", "= '0;"),
        adapted.replace("sense_bval[0]", "sense_bval[1]"),
    ] {
        b.put("dut.sv", &bypass);
        let doc = run(&b, "verilator", "sampled", &[], 3);
        assert!(doc.contains("BACKEND_LACKS_4STATE_POWER"), "{doc}");
    }
    b.put("map.json", &crossings(r#"{"port":"q"}"#));
    for masked in [
        adapted.clone(),
        adapted
            .replace(
                "assign zams_dpi::drive_bval",
                "wire dead = 1'b0; assign zams_dpi::drive_bval",
            )
            .replace("sense_bval[0],1'b0", "sense_bval[0],dead"),
    ] {
        b.put("dut.sv", &masked);
        let doc = run(&b, "verilator", "sampled", &[], 3);
        assert!(doc.contains("drive_bval"), "{doc}");
    }
    b.put(
        "dut.sv",
        &adapted.replace("sense_bval[0],1'b0", "sense_bval[0],~iso"),
    );
    run(&b, "verilator", "sampled", &[], 1);
    assert_eq!(
        transitions(&b, "q"),
        [(0, 'x'), (2, '1'), (4, 'x'), (8, '1'), (9, 'x')]
    );
    b.put("dut.sv", &adapted);
    b.put("map.json", &crossings(r#"{"port":"a"}"#));
    run(&b, "verilator", "sampled", &[], 1);
    assert_eq!(transitions(&b, "echo"), [(0, '1'), (4, 'x'), (8, '0')]);
}

fn compare_result(a: &Json, b: &Json) {
    for k in ["checks", "runs"] {
        assert_eq!(format!("{:?}", a[k]), format!("{:?}", b[k]));
    }
    for k in [
        "committed_trajectory_hash",
        "event_log_hash",
        "structure_sha256",
    ] {
        assert_eq!(a["summary"][k].string(), b["summary"][k].string());
    }
}

#[test]
fn ckp4_replays_partial_enable_clamped_latch_and_sticky_x_on_one_and_four_threads() {
    if !installed("iverilog") {
        return;
    }
    for mode in ["sampled", "event"] {
        for (map, code) in [
            (MAP.to_owned(), 0),
            (crossings(r#"{"port":"q"},{"port":"a"}"#), 1),
        ] {
            let b = bench();
            b.put("map.json", &map);
            let mut reference = None;
            for threads in ["1", "4"] {
                let first = format!("first-{threads}.ckp");
                let last = format!("last-{threads}.ckp");
                let trial = |extra: &[&str]| {
                    let args = [&["--threads", threads, "--tick", "10fs"][..], extra].concat();
                    json::parse(&run(&b, "icarus", mode, &args, code))
                };
                let cold = trial(&["--save-at", "2ps", "--save-state", &first]);
                let bytes = recordings(&b);
                assert!(b.read(&first).starts_with(b"ZAMSCOSIMCKP4"));
                let warm = trial(&[
                    "--restart",
                    &first,
                    "--save-at",
                    "6ps",
                    "--save-state",
                    &last,
                ]);
                compare_result(&warm, &cold);
                assert_eq!(bytes, recordings(&b));
                let replay = trial(&["--restart", &last]);
                compare_result(&replay, &cold);
                assert_eq!(bytes, recordings(&b));
                if let Some((doc, trace)) = &reference {
                    compare_result(doc, &cold);
                    assert_eq!(trace, &bytes);
                } else {
                    reference = Some((cold, bytes));
                }
            }
        }
    }
}

#[test]
fn checkpoint_binds_the_cell_and_rebuilds_an_unfinished_supply_dwell() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    let map = crossings(r#"{"port":"q","iso_en":"iso","clamp":0}"#);
    b.put("map.json", &map);
    b.put(
        "d.sp",
        &DECK
            .replace("Vdd ", ".param cosim_power_vdd__dwell_fs=1000\nVdd ")
            .replace("0 0 1p 0 1.8p 1", "0 1 1p 0 1.8p 1"),
    );
    let cold = json::parse(&run(
        &b,
        "icarus",
        "sampled",
        &["--save-at", "4ps", "--save-state", "cut"],
        0,
    ));
    let trace = recordings(&b);
    assert_eq!(check(&cold, "brownout", "vdd")["t_s"].number(), 5e-12);
    let replay = json::parse(&run(&b, "icarus", "sampled", &["--restart", "cut"], 0));
    compare_result(&cold, &replay);
    assert_eq!(trace, recordings(&b));
    for args in [
        &["--restart", "cut", "--held-drive"][..],
        &["--restart", "cut", "--set", "cosim_power_vdd__dwell_fs=500"],
    ] {
        run(&b, "icarus", "sampled", args, 3);
    }
    b.put("map.json", &map.replace(r#""clamp":0"#, r#""clamp":1"#));
    let doc = run(&b, "icarus", "sampled", &["--restart", "cut"], 3);
    assert!(doc.contains("mismatch"), "{doc}");
}

#[test]
fn four_state_uses_physical_supply_ownership_without_an_isolation_list() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    let map = MAP.replace(
        r#""port":"q","node":"q""#,
        r#""port":"q","node":"q","vdd":"vdd""#,
    );
    let (_, tail) = map.split_once("]}]").unwrap();
    b.put(
        "map.json",
        &format!(
            r#"{{"schema_version":4,"power_domains":[{{"rail":"vdd","four_state":true}}]{tail}"#
        ),
    );
    let doc = json::parse(&run(&b, "icarus", "sampled", &[], 1));
    assert_eq!(check(&doc, "isolation", "q")["status"].string(), "FAIL");
    assert_eq!(transitions(&b, "q"), [(0, '1'), (4, 'x'), (8, '1')]);
    assert_eq!(transitions(&b, "aux"), [(0, '0')]);

    // A clamp on another crossing cannot exempt q from its own supply.
    let map = crossings(r#"{"port":"aux","iso_en":"iso","clamp":1}"#).replace(
        r#""port":"q","node":"q""#,
        r#""port":"q","node":"q","vdd":"vdd""#,
    );
    b.put("map.json", &map);
    let doc = json::parse(&run(&b, "icarus", "sampled", &[], 1));
    assert_eq!(check(&doc, "isolation", "q")["status"].string(), "FAIL");
    assert_eq!(check(&doc, "isolation", "aux")["status"].string(), "PASS");
}

#[test]
fn malformed_or_ambiguous_cells_fail_before_publication() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    for (entries, reason) in [
        (
            r#"{"port":"a","iso_en":"q","clamp":1}"#,
            "arrives after OPEN",
        ),
        (r#"{"port":"a"},{"port":"A"}"#, "conflicting"),
        (
            r#"{"port":"a","iso_en":"iso","clamp":0},{"port":"iso"}"#,
            "conflicting",
        ),
        (
            r#"{"port":"q","iso_en":"iso","clamp":"keep"}"#,
            "clamp requires",
        ),
        (r#"{"port":"q","iso_en":"iso"}"#, "both iso_en and clamp"),
        (r#"{"port":"absent"}"#, "missing or ambiguous"),
        (
            r#"{"port":"q","iso_en":"iso","clamp":0,"dwell_fs":-1}"#,
            "dwell_fs",
        ),
    ] {
        b.put("map.json", &crossings(entries));
        let out = run(&b, "icarus", "sampled", &[], 3);
        assert!(out.contains(reason), "{out}");
        assert!(!b.0.join("cosim.events").exists());
    }
}

#[test]
fn separate_islands_share_a_clock_without_sharing_rail_history() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "d.sp",
        &DECK.replace("3.8p 0 7p 0 7.8p", "3.81p 0 4p 0 4.81p"),
    );
    b.put(
        "e.sp",
        &DECK.replace("3p 1 3.8p 0 7p 0 7.8p", "5p 1 5.81p 0 6p 0 6.81p"),
    );
    b.put("map.json", r#"{"schema_version":4,"power_domains":[
        {"rail":"x.vdd","isolation":[{"port":"q","iso_en":"iso","clamp":0,"dwell_fs":100}]},
        {"rail":"y.vdd","isolation":[{"port":"aux"}]}],
        "structure":{"islands":{"x":"d.sp","y":"e.sp"},"settings":{"vdd":1,"tr_ps":0},"sample_ps":1,"ports":{
        "a2d":[{"port":"a","node":"x.data"},{"port":"iso","node":"x.en"}],
        "d2a":[{"port":"q","node":"y.q"},{"port":"echo","node":"y.echo"},{"port":"aux","node":"x.aux"}]}}}"#);
    let trial = |threads| {
        run(
            &b,
            "icarus",
            "event",
            &["--threads", threads, "--tick", "10fs"],
            1,
        )
    };
    let serial = trial("1");
    assert!(serial.contains(r#""threads":1"#));
    let bytes = recordings(&b);
    assert_eq!(
        serial,
        trial("4").replacen(r#""threads":4"#, r#""threads":1"#, 1)
    );
    assert_eq!(bytes, recordings(&b));
    let doc = json::parse(&serial);
    assert_eq!(check(&doc, "isolation", "q")["status"].string(), "PASS");
    assert_eq!(check(&doc, "isolation", "aux")["status"].string(), "FAIL");
    assert_eq!(transitions(&b, "q"), [(0, '1'), (164, '0'), (864, '1')]);
    assert_eq!(transitions(&b, "aux"), [(0, '0'), (549, 'x'), (665, '0')]);
}

#[test]
fn issue_1019_dpi_masks_after_module_blocks_preserve_isolation_events() {
    if !verilator::available() {
        return;
    }
    let b = bench();
    b.put("map.json", &crossings(r#"{"port":"q"},{"port":"a"}"#));
    let sense = "assign zams_dpi :: sense_four_state = '1;";
    let drive = "assign\nzams_dpi::drive_bval = {1'b0,zams_dpi::sense_bval[0],~iso};";
    let init = "reg n; initial begin n = 0; end";
    let function = "function f(input x); f = x; endfunction";
    let mut reference = None;
    for items in [
        format!("{sense}\n{drive}\n{init}\n{function}"),
        format!("{init}\n{sense}\n{function}\n{drive}"),
    ] {
        b.put(
            "dut.sv",
            &DUT.replace("endmodule", &format!("{items}\nendmodule")),
        );
        run(&b, "verilator", "sampled", &[], 1);
        let events = b.read("cosim.events");
        assert_eq!(reference.get_or_insert_with(|| events.clone()), &events);
    }
    let duplicate = format!("{sense}\n{init}\n{sense}\n{drive}\nendmodule");
    b.put("dut.sv", &DUT.replace("endmodule", &duplicate));
    assert!(run(&b, "verilator", "sampled", &[], 3).contains("multiple sense_four_state masks"));
}
