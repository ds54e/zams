#[path = "../support/wave_a.rs"]
mod wave_a;
use wave_a::*;

#[test]
fn legacy_maps_report_all_pointers_even_before_backend_selection() {
    let b = Bench::new();
    for version in [1, 2] {
        b.put("map.json",&format!(r#"{{"schema_version":{version},"low_ratio":0.4,"probes":[],"a2d":[],"timing_checks":[{{"setup_ps":2,"hold_ps":1}}],"adc_spectrum":{{"code":"c","strobe":"s"}}}}"#));
        for backend in [&[][..], &["--digital-backend", "icarus"]] {
            let out = b.run(
                &[
                    &[
                        "cosim",
                        "d.sp",
                        "dut.sv",
                        "--connect",
                        "map.json",
                        "--top",
                        "dut",
                    ][..],
                    backend,
                ]
                .concat(),
                3,
            );
            let s = String::from_utf8_lossy(&out.stderr);
            for part in [
                "MAP-SCHEMA-V3",
                "/a2d -> /structure/ports/a2d",
                "/timing_checks/0/setup_ps -> /checks/setup_hold/0/setup_ps",
                "/timing_checks/0/hold_ps",
                "/probes -> /observe/probes",
                "/low_ratio -> /structure/settings/low_ratio",
                "/structure/captures/adc/strobe",
            ] {
                assert!(s.contains(part), "{part} {s}")
            }
        }
    }
}
#[test]
fn only_structure_participates_in_trajectory_identity() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    let hash = |map: &str| {
        b.cosim(map, "icarus", &[], 0)["summary"]["structure_sha256"]
            .string()
            .to_string()
    };
    let original = hash(MAP);
    assert_eq!(original.len(), 64);
    for edit in [
        OBS.to_owned(),
        format!(r#"{CHECK},"report":{{"report_only":true}}"#),
        r#""report":{"worst":3}"#.to_owned(),
    ] {
        assert_eq!(original, hash(&extended(&edit)));
    }
    let change = |v: &str| {
        MAP.replace(
            r#""ports":"#,
            &format!(r#""settings":{{"high_ratio":{v}}},"ports":"#),
        )
    };
    assert_ne!(original, hash(&change("0.61")));
    assert_eq!(hash(&change("0.610")), hash(&change("6.1e-1")));
    assert_ne!(
        original,
        hash(&MAP.replace(r#""ports":"#, r#""timing_max_step_ps":0.1,"ports":"#))
    );
}
#[test]
fn misplaced_and_duplicate_fields_rejected() {
    let b = Bench::new();
    for bad in [
        extended(r#""observe":{"sample_ps":1}"#),
        extended(r#""checks":{"unknown":[]}"#),
        extended(r#""observe":{},"observe":{}"#),
        extended(r#""observe":{"rtl":[{"name":"n","path":"a[0]"}]}"#),
    ] {
        b.cosim(&bad, "icarus", &[], 3);
    }
}

#[test]
fn recording_layout_is_checked_only_when_restoring_recordings() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    b.cosim(
        MAP,
        "icarus",
        &["--save-at", "8ps", "--save-state", "image"],
        0,
    );
    let changed = extended(r#""observe":{"probes":["a"]}"#);
    b.cosim(&changed, "icarus", &["--restart", "image"], 3);
    b.cosim(&changed, "icarus", &["--restart", "image", "--no-wave"], 0);
    b.cosim(
        &extended(r#""report":{"worst":2}"#),
        "icarus",
        &["--restart", "image"],
        0,
    );
}

#[test]
fn adc_capture_is_structural_even_without_spectrum_report() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    b.put("dut.sv","`timescale 1ps/1fs\nmodule dut(input a,output q);assign q=a;reg done=0; wire [1:0] code=2; initial begin #7 done=1; #1 done=0; end endmodule\n");
    let map = MAP.replace(
        "\"ports\":",
        r#""captures":{"adc":{"strobe":"done","code":"code"}},"ports":"#,
    );
    let base = b.cosim(MAP, "icarus", &[], 0);
    let run = b.cosim(
        &map,
        "icarus",
        &["--save-at", "8ps", "--save-state", "image"],
        0,
    );
    assert_ne!(
        base["summary"]["structure_sha256"].string(),
        run["summary"]["structure_sha256"].string()
    );
    assert!(run["summary"]["ipc_exchanges"].number() > base["summary"]["ipc_exchanges"].number());
    let restored = b.cosim(&map, "icarus", &["--restart", "image"], 0);
    assert_eq!(
        restored["summary"]["event_log_hash"].string(),
        run["summary"]["event_log_hash"].string()
    );
}

fn v4(structure: &str, roots: &str) -> String {
    let map = MAP
        .replace(r#""schema_version":3"#, r#""schema_version":4"#)
        .replace(r#""ports":"#, &format!(r#"{structure}"ports":"#));
    format!("{}{roots}}}", map.strip_suffix('}').unwrap())
}

#[test]
fn map_v4_snapshots_and_power_domains_reach_the_run() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    let base = b.cosim(MAP, "icarus", &[], 0);
    let bare = b.cosim(&v4("", ""), "icarus", &[], 0);
    for key in ["structure_sha256", "event_log_hash"] {
        assert_eq!(
            base["summary"][key].string(),
            bare["summary"][key].string(),
            "{key}"
        );
    }
    // The source ramps from 0 at 4 ps to 1 V at 5 ps.
    let map = v4(
        r#""snapshots":[{"t":2e-12,"probes":["a"]},{"t":4.5e-12,"probes":["a","V(vdd,a)"]},{"t":8e-12,"probes":["v(a)"]}],"#,
        r#","power_domains":[{"rail":"vdd"}]"#,
    );
    let run = b.cosim(&map, "icarus", &[], 0);
    for (name, want) in [
        ("v(a)@2e-12", 0.),
        ("v(a)@4.5e-12", 0.5),
        ("v(vdd,a)@4.5e-12", 0.5),
        ("v(a)@8e-12", 1.),
    ] {
        let got = run["runs"].array()[0]["results"][name].number();
        assert!((got - want).abs() < 1e-6, "{name} {got}");
    }
}

#[test]
fn map_v4_snapshots_resolve_each_island() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    let run = |probe: &str, code| {
        b.put("map.json", &format!(
            r#"{{"schema_version":4,"structure":{{"islands":{{"x":"d.sp","y":{{"deck":"e.sp"}}}},"settings":{{"vdd":1}},"ports":{{"a2d":[{{"port":"a","node":"x.a"}}],"d2a":[{{"port":"q","node":"y.q"}}]}},"snapshots":[{{"t":4.5e-12,"probes":["x.a","{probe}"]}}]}},"power_domains":[{{"rail":"x.vdd"}}]}}"#
        ));
        b.run(
            &[
                "cosim",
                "dut.sv",
                "--top",
                "dut",
                "--connect",
                "map.json",
                "--digital-backend",
                "icarus",
                "--no-wave",
            ],
            code,
        )
    };
    std::fs::copy(b.0.join("d.sp"), b.0.join("e.sp")).unwrap();
    let out = run("V(y.vdd,y.q)", 0);
    let text = String::from_utf8(out.stdout).unwrap();
    assert!(text.contains("x.v(a)@4.5e-12 = 5.0000"), "{text}");
    assert!(text.contains("y.v(vdd,q)@4.5e-12 = 1.0000"), "{text}");
    let out = run("V(x.vdd,y.q)", 3);
    let text = String::from_utf8(out.stderr).unwrap();
    assert!(text.contains("crosses islands"), "{text}");
}

#[test]
fn map_v4_errors_exit_with_a_reason() {
    if !installed("iverilog") {
        return;
    }
    let b = Bench::new();
    for (map, reason) in [
        (
            v4(r#""snapshots":[{"t":1e-12,"probes":["a","V(a)"]}],"#, ""),
            "duplicate column",
        ),
        (v4("", r#","ghost":1"#), "MAP_UNKNOWN_KEY"),
        (
            extended(r#""power_domains":[{"rail":"vdd"}]"#),
            "MAP_SCHEMA_TOO_NEW",
        ),
        (
            v4(r#""snapshots":[{"t":1e-9,"probes":["a"]}],"#, ""),
            "after the transient stop",
        ),
        (
            v4(r#""snapshots":[{"t":1e-12,"probes":["ghost"]}],"#, ""),
            "ghost",
        ),
        (v4("", r#","power_domains":[{"rail":"ghost"}]"#), "ghost"),
        // The declaration protects the rail from DUT outputs.
        (v4("", r#","power_domains":[{"rail":"q"}]"#), "supply rail"),
        (
            v4("", r#","power_domains":[{"rail":"vdd","four_state":true}]"#),
            "power rail vdd requires v_off",
        ),
        // With a fixed pad supply the declared rail owns no crossings.
        (
            v4(
                r#""settings":{"vdd":1},"#,
                r#","power_domains":[{"rail":"vdd","four_state":true}]"#,
            ),
            "BACKEND_LACKS_4STATE_POWER",
        ),
    ] {
        b.put("map.json", &map);
        let out = b.run(
            &[
                "cosim",
                "d.sp",
                "dut.sv",
                "--top",
                "dut",
                "--connect",
                "map.json",
                "--digital-backend",
                "icarus",
            ],
            3,
        );
        let s = String::from_utf8_lossy(&out.stderr);
        assert!(s.contains(reason), "{reason}: {s}");
    }
}
