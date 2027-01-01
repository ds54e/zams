use super::*;
use std::collections::BTreeMap;

fn deck(resistance: u32, step: &str) -> String {
    format!(
        "RC island\nVdd vdd 0 1\nR1 pad out {resistance}\nC1 out 0 10f\n.tran {step} 180p\n.end\n"
    )
}

fn simulate(b: &Bench, tag: &str, mode: &str, grid: &str, islands: &[&str]) {
    let combined = islands.len() > 1;
    let mut drives = Vec::new();
    let mut senses = Vec::new();
    for name in islands {
        let local = if combined {
            format!(r#""island":"{name}","#)
        } else {
            String::new()
        };
        let prefix = if combined {
            format!("{name}.")
        } else {
            String::new()
        };
        drives.push(format!(r#"{{{local}"port":"{name}_drive","node":"pad"}}"#));
        senses.push(format!(r#"{{"port":"{name}_sense","node":"{prefix}out"}}"#));
    }
    let decks = if combined {
        r#""islands":{"slow":"slow.sp","fast":"fast.sp"},"#
    } else {
        ""
    };
    b.put(
        "inputs/map.json",
        &format!(
            r#"{{"schema_version":3,"structure":{{{decks}"bindings":{{"unmapped":"open"}},"sample_ps":9,"ports":{{"d2a":[{}],"a2d":[{}]}}}}}}"#,
            drives.join(","),
            senses.join(",")
        ),
    );
    let file = |ext| format!("{tag}.{ext}");
    let (wave, events, vcd) = (file("zwf"), file("events"), file("vcd"));
    let mut args = vec![
        "cosim",
        "--mode",
        mode,
        "--wave-grid",
        grid,
        "--sv",
        "dut.sv",
        "--top",
        "dut",
        "--connect",
        "inputs/map.json",
        "--wave-out",
        &wave,
        "--event-log",
        &events,
        "--vcd-out",
        &vcd,
    ];
    let path = format!("inputs/{}.sp", islands[0]);
    if !combined {
        args.extend(["--netlist", &path]);
    }
    success(b.run(&args));
}

fn bits(wave: &mut Reader<File>, label: &str) -> Vec<u64> {
    column(wave, label).into_iter().map(f64::to_bits).collect()
}

fn sample_keys(times: &[u64]) -> impl Iterator<Item = (u64, bool)> + '_ {
    times
        .iter()
        .enumerate()
        .map(|(i, &t)| (t, times.get(i + 1) == Some(&t)))
}

#[test]
fn independent_rc_islands_match_isolated_runs_at_zero_ulp() {
    let b = Bench::new();
    fs::create_dir(b.0.join("inputs")).unwrap();
    b.put("inputs/fast.sp", &deck(500, "0.7p"));
    b.put("inputs/slow.sp", &deck(1900, "4p"));
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module dut(output reg fast_drive, slow_drive, input fast_sense, slow_sense);
initial begin fast_drive=0; #17 fast_drive=1; #64 fast_drive=0; end
initial begin slow_drive=0; #31 slow_drive=1; #61 slow_drive=0; end
endmodule",
    );
    for (mode, grid) in [
        ("event", "uniform"),
        ("sampled", "uniform"),
        ("event", "adaptive"),
    ] {
        let tag = format!("{mode}-{grid}");
        simulate(&b, &tag, mode, grid, &["fast", "slow"]);
        let mut merged = b.wave(&format!("{tag}.zwf"));
        let times = bits(&mut merged, "time_s");
        let events = String::from_utf8(b.bytes(&format!("{tag}.events"))).unwrap();
        let vcd = String::from_utf8(b.bytes(&format!("{tag}.vcd"))).unwrap();
        let indices: BTreeMap<_, _> = sample_keys(&times).zip(0..).collect();
        assert_eq!(indices.len(), times.len());
        assert!(times.windows(2).all(|t| t[0] <= t[1]));
        let paired: Vec<_> = sample_keys(&times)
            .filter_map(|(t, left)| left.then_some(t))
            .collect();
        if grid == "adaptive" {
            assert_eq!(
                paired,
                [17., 31., 81., 92.].map(|ps| (ps * 1e-12_f64).to_bits())
            );
        } else {
            assert!(paired.is_empty());
        }
        for name in ["fast", "slow"] {
            let isolated = format!("{tag}-{name}");
            simulate(&b, &isolated, mode, grid, &[name]);
            let mut reference = b.wave(&format!("{isolated}.zwf"));
            let oracle = bits(&mut reference, "time_s");
            if grid == "uniform" {
                assert_eq!(times, oracle);
                assert_eq!(times.len(), 21);
            }
            for node in ["pad", "out", "0", "vdd"] {
                let label = format!("v({name}.{node})");
                let values = bits(&mut merged, &label);
                let expected = bits(&mut reference, &format!("v({node})"));
                for ((time, left), value) in sample_keys(&oracle).zip(expected) {
                    // Adaptive recordings can also contain budget-only host exchanges.
                    if let Some(&i) = indices.get(&(time, left)) {
                        assert_eq!(
                            values[i],
                            value,
                            "{tag} {label} at {} s",
                            f64::from_bits(time)
                        );
                    } else {
                        assert!(!left, "lost pre-edge sample");
                        assert_eq!(grid, "adaptive");
                        let ps = (f64::from_bits(time) / 1e-12).round();
                        assert_eq!(ps * 1e-12, f64::from_bits(time), "lost mesh endpoint");
                    }
                }
                let vcd_ref = format!("\\{label} $end");
                let declaration = vcd
                    .lines()
                    .find(|l| l.starts_with("$var real 64 ") && l.ends_with(&vcd_ref))
                    .unwrap();
                let id = declaration.split_whitespace().nth(3).unwrap();
                let exported: Vec<_> = vcd
                    .lines()
                    .filter_map(|line| {
                        let (real, signal) = line.strip_prefix('r')?.split_once(' ')?;
                        (signal == id).then(|| real.parse::<f64>().unwrap().to_bits())
                    })
                    .collect();
                let mut changes = values;
                changes.dedup();
                assert_eq!(exported, changes, "VCD {label}");
            }
            let reference_log = String::from_utf8(b.bytes(&format!("{isolated}.events"))).unwrap();
            let selected: Vec<_> = events
                .lines()
                .filter(|l| l.contains(&format!("\t{name}_")))
                .collect();
            assert_eq!(selected, reference_log.lines().collect::<Vec<_>>());
            assert_eq!(
                edges(reference_log.as_bytes(), &format!("{name}_sense")).len(),
                2
            );
        }
    }
}

#[test]
fn island_map_rejects_ambiguous_nodes_and_cross_island_rails() {
    let b = Bench::new();
    b.put("rc.sp", &deck(500, "1p"));
    b.put("dut.sv", "module dut(input a); endmodule");
    for (pin, diagnostic) in [
        (r#""node":"out""#, "expected island.node"),
        (r#""island":"missing","node":"out""#, "unknown island"),
        (r#""node":"one.out","vdd":"two.vdd""#, "cross-island"),
    ] {
        b.put(
            "map.json",
            &format!(
                r#"{{"schema_version":3,"structure":{{"islands":{{"one":"rc.sp","two":"rc.sp"}},"ports":{{"a2d":[{{"port":"a",{pin}}}]}}}}}}"#
            ),
        );
        let out = b.run(&[
            "cosim",
            "--sv",
            "dut.sv",
            "--top",
            "dut",
            "--connect",
            "map.json",
        ]);
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains(diagnostic));
        assert!(!b.0.join("cosim.zwf").exists());
    }
}

#[test]
fn hierarchical_node_and_named_island_require_an_unambiguous_owner() {
    let b = Bench::new();
    b.put("main.sp", "default hierarchy\nVdd vdd 0 1\n.subckt divider p\nR1 p out 1k\nR2 out 0 1k\n.ends\nX1 vdd divider\n.tran 1p 10p");
    b.put(
        "other.sp",
        "named island\nVdd vdd 0 1\nVout out 0 0.75\n.tran 1p 10p",
    );
    b.put("dut.sv", "module dut(input a); endmodule");
    let map = |pin: &str| {
        b.put(
            "map.json",
            &format!(r#"{{"schema_version":3,"structure":{{"islands":{{"x1":"other.sp"}},"ports":{{"a2d":[{{"port":"a",{pin}}}]}}}}}}"#),
        )
    };
    map(r#""node":"x1.out""#);
    let check = |args: &[&str]| {
        let out = b.cosim_top("main.sp", "dut", args);
        assert!(
            !out.status.success()
                && String::from_utf8_lossy(&out.stderr)
                    .contains("ambiguous analog node \"x1.out\""),
            "{out:?}"
        );
    };
    check(&[]);
    map(r#""island":"x1","node":"out""#);
    check(&["--probe", "v(x1.out)"]);
    success(b.cosim_top("main.sp", "dut", &[]));
    assert_eq!(column(&mut b.wave("cosim.zwf"), "v(x1.out)")[0], 0.75);

    // Only the hierarchical spelling resolves after removing the island's out.
    b.put("other.sp", "other\nVdd vdd 0 1\n.tran 1p 10p");
    map(r#""node":"x1.out""#);
    success(b.cosim_top(
        "main.sp",
        "dut",
        &["--wave-out", "local.zwf", "--event-log", "local.events"],
    ));
    assert!((column(&mut b.wave("local.zwf"), "v(x1.out)")[0] - 0.5).abs() < 1e-9);
}

#[test]
fn hierarchical_node_uses_unnamed_deck_ie_card_instead_of_named_island_prefix() {
    let b = Bench::new();
    // Unnamed deck drives hierarchical node x1.out to 0.8 V with embedded vsup=1.0 V
    // (0.8 V > 0.7 V -> logic 1). Named island x1 has vsup=3.0 V (0.8 V < 0.9 V -> logic 0)
    // and no node named out, so x1.out belongs to the unnamed deck.
    b.put(
        "main.sp",
        "simulator lang=spectre
subckt divider (p)
R1 (p out) resistor r=200
R2 (out 0) resistor r=800
ends
Vdd (vdd 0) vsource dc=1.0
x1 (vdd) divider
amsd { ie vsup=1.0 }
run tran stop=10p",
    );
    b.put(
        "other.sp",
        "simulator lang=spectre
Vdd (vdd 0) vsource dc=3.0
amsd { ie vsup=3.0 }
run tran stop=10p",
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule dut(input wire a); endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"islands":{"x1":"other.sp"},"ports":{"a2d":[{"port":"a","node":"x1.out"}]}}}"#,
    );
    let out = success(b.cosim_top(
        "main.sp",
        "dut",
        &[
            "--probe",
            "d(a)",
            "--wave-out",
            "ie.zwf",
            "--event-log",
            "ie.events",
        ],
    ));
    let logic = out
        .lines()
        .find_map(|line| line.strip_prefix("d(a) = "))
        .unwrap();
    assert_eq!(
        logic.trim().parse::<f64>().unwrap(),
        1.0,
        "expected unnamed deck vsup=1.0 IE card: {out}"
    );
    // Under vsup=auto with domains for both unnamed deck and named island x1,
    // x1.out (owned by unnamed deck) must exclude x1's domain without false ambiguity.
    b.put(
        "main.sp",
        "simulator lang=spectre
subckt divider (p)
R1 (p out) resistor r=200
R2 (out 0) resistor r=800
ends
Vdd (vdd 0) vsource dc=1.0
x1 (vdd) divider
amsd { ie vsup=auto }
run tran stop=10p",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"islands":{"x1":"other.sp"},"domains":{"core":{"vdd":"vdd","vss":"0"},"aux":{"vdd":"x1.vdd","vss":"0"}},"ports":{"a2d":[{"port":"a","node":"x1.out"}]}}}"#,
    );
    let out = success(b.cosim_top(
        "main.sp",
        "dut",
        &[
            "--probe",
            "d(a)",
            "--wave-out",
            "auto.zwf",
            "--event-log",
            "auto.events",
        ],
    ));
    let logic = out
        .lines()
        .find_map(|line| line.strip_prefix("d(a) = "))
        .unwrap();
    assert_eq!(
        logic.trim().parse::<f64>().unwrap(),
        1.0,
        "expected unnamed deck auto domain (core vdd=1.0 V) without ambiguity: {out}"
    );
    // Conversely, a named island pin with an unqualified local vdd override must still
    // match that named island's qualified domain even when an unnamed deck is present.
    b.put(
        "other.sp",
        "simulator lang=spectre
Vvi (vi 0) vsource dc=1.0
Vss (ss 0) vsource dc=0.0
Vsig (sig 0) vsource dc=0.8
amsd { ie vsup=auto }
run tran stop=10p",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"islands":{"x1":"other.sp"},"domains":{"core":{"vdd":"vdd","vss":"0"},"aux":{"vdd":"x1.vi","vss":"x1.ss"}},"ports":{"a2d":[{"port":"a","island":"x1","node":"sig","vdd":"vi"}]}}}"#,
    );
    let out = success(b.cosim_top(
        "main.sp",
        "dut",
        &[
            "--probe",
            "d(a)",
            "--wave-out",
            "local_vdd.zwf",
            "--event-log",
            "local_vdd.events",
        ],
    ));
    let logic = out
        .lines()
        .find_map(|line| line.strip_prefix("d(a) = "))
        .unwrap();
    assert_eq!(
        logic.trim().parse::<f64>().unwrap(),
        1.0,
        "expected named island local vdd=vi override to match aux domain x1.vi/x1.ss: {out}"
    );
}

#[test]
fn parasitics_require_one_loaded_island() {
    let b = Bench::new();
    let rc = "grounded RC\nVdd vdd 0 1\nR1 vdd out 1k\nC1 out 0 1p\n.tran 1p 10p";
    b.put("one.sp", rc);
    b.put("two.sp", rc);
    b.put(
        "load.dspf",
        "*|DSPF 1.0\n*|GROUND_NET 0\n*|NET out 1f\nCload out 0 1f\n",
    );
    b.put("dut.sv", "module dut(input a); endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"islands":{"one":"one.sp"},"ports":{"a2d":[{"port":"a","node":"one.out"}]}}}"#,
    );
    let args = ["--parasitics", "load.dspf"];
    let out = b.cosim_top("two.sp", "dut", &args);
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr)
                .contains("--parasitics requires a single analog deck"),
        "{out:?}"
    );
    // The identical --netlist path is de-duplicated before checking ownership.
    success(b.cosim_top("one.sp", "dut", &args));
}

#[test]
fn fine_uniform_grid_is_batched_across_quiet_islands() {
    let b = Bench::new();
    b.put("dut.sv", "module dut(input a); endmodule");
    b.put("map.json", r#"{"schema_version":3,"structure":{"islands":{"a":"ramp.sp","b":"quiet.sp"},"sample_ps":1,"ports":{"a2d":[{"port":"a","node":"a.vdd"}]}},"observe":{"probes":["a.ramp","b.out"]}}"#);
    b.put(
        "ramp.sp",
        "ramp\nVdd vdd 0 1\nVr ramp 0 PWL(0 0 64n 1)\n.tran 9n 64n 0 9n",
    );
    b.put("quiet.sp", "quiet\nVout out 0 3\n.tran 32n 64n 0 32n");
    let report = success(named_run(&b, "uniform", &["--wave-grid", "uniform"]));
    let budgets: usize = report
        .lines()
        .find_map(|s| s.strip_prefix("exchanges_budget="))
        .unwrap()
        .parse()
        .unwrap();
    assert!(budgets > 0, "{report}");
    let mut wave = b.wave("uniform.zwf");
    assert_eq!(wave.rows(), 64_001);
    let times = column(&mut wave, "time_s");
    let ramps = column(&mut wave, "v(a.ramp)");
    let quiet = column(&mut wave, "v(b.out)");
    for (i, ((t, ramp), out)) in times.into_iter().zip(ramps).zip(quiet).enumerate() {
        assert_eq!(t, i as f64 * 1e-12);
        assert!((ramp - t / 64e-9).abs() < 1e-12);
        assert!((out - 3.).abs() < 1e-12);
    }
}

#[test]
fn a_supply_alias_on_the_first_pin_keeps_the_rail_column_name() {
    let b = Bench::new();
    b.put(
        "deck.sp",
        "supplies\nVdd vdd 0 1\nR1 vdd 0 1k\n.tran 1p 10p\n.end",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"zero","node":"gnd"}]}}}"#,
    );
    b.put("dut.sv", "module dut(input zero); endmodule");
    success(b.cosim_top("deck.sp", "dut", &[]));
    assert_eq!(
        b.wave("cosim.zwf").labels(),
        ["time_s", "v(0)", "v(vdd)", "d(zero)"]
    );
}

fn named_run(b: &Bench, tag: &str, extra: &[&str]) -> Output {
    let wave = format!("{tag}.zwf");
    let events = format!("{tag}.events");
    let mut args = vec![
        "cosim",
        "--sv",
        "dut.sv",
        "--top",
        "dut",
        "--connect",
        "map.json",
        "--wave-out",
        &wave,
        "--event-log",
        &events,
    ];
    args.extend_from_slice(extra);
    b.run(&args)
}

fn same_recordings(b: &Bench, left: &str, right: &str) {
    for ext in ["zwf", "events"] {
        assert!(
            b.bytes(&format!("{left}.{ext}")) == b.bytes(&format!("{right}.{ext}")),
            "{left} differs from {right} in {ext}"
        );
    }
}

#[test]
fn named_noise_streams_survive_reordering_isolation_and_mid_cell_restore() {
    let b = Bench::new();
    // Identical components, sources, steps and drives expose accidental reuse
    // of the same noise stream across the two instances.
    let rc = "noisy RC\nVdd vdd 0 1\nR1 pad out 1k\nC1 out 0 1p\n.tran 20p 4n\n.end";
    b.put("a.sp", rc);
    b.put("b.sp", rc);
    b.put(
        "dut.sv",
        "`timescale 1ps/1ps
module dut(output reg a=0, output wire b, input sa, sb);
assign b = a;
initial begin #1370 a = 1; #630 a = 0; #1350 a = 1; end
endmodule",
    );
    let map = |names: &[&str]| {
        let fields =
            |f: &dyn Fn(&str) -> String| names.iter().map(|n| f(n)).collect::<Vec<_>>().join(",");
        format!(
            r#"{{"schema_version":3,"structure":{{"islands":{{{}}},"bindings":{{"unmapped":"open"}},"sample_ps":10,"ports":{{"d2a":[{}],"a2d":[{}]}}}}}}"#,
            fields(&|n| format!(r#""{n}":"{n}.sp""#)),
            fields(&|n| format!(r#"{{"port":"{n}","node":"{n}.pad"}}"#)),
            fields(&|n| format!(r#"{{"port":"s{n}","node":"{n}.out"}}"#))
        )
    };
    let combined = map(&["a", "b"]);
    b.put("map.json", &combined);
    let noise = [
        "--noise-fmax",
        "500meg",
        "--noise-seed",
        "18446744073709551615",
    ];
    let run = |tag: &str, flags: &[&str]| named_run(&b, tag, &[&noise[..], flags].concat());
    for (mode, grid) in [
        ("event", "uniform"),
        ("event", "adaptive"),
        ("sampled", "uniform"),
    ] {
        let tag = format!("{mode}-{grid}");
        let image = format!("{tag}.ckpt");
        let common = ["--mode", mode, "--wave-grid", grid];
        success(run(&tag, &common));
        let saved = format!("{tag}-saved");
        let result = run(
            &saved,
            &[
                &common[..],
                &["--save-at", "1370ps", "--save-state", &image],
            ]
            .concat(),
        );
        assert!(
            String::from_utf8_lossy(&result.stderr).contains("checkpoint at 1370 ps"),
            "{result:?}"
        );
        success(result);
        same_recordings(&b, &tag, &saved);
        let resumed = format!("{tag}-resumed");
        success(run(
            &resumed,
            &[&common[..], &["--restart", &image]].concat(),
        ));
        same_recordings(&b, &tag, &resumed);
    }

    let mut combined_wave = b.wave("event-uniform.zwf");
    let a = bits(&mut combined_wave, "v(a.out)");
    let other = bits(&mut combined_wave, "v(b.out)");
    assert_ne!(
        a, other,
        "identical decks must have independent source draws"
    );
    // Flip only the high seed bit to catch truncation or an ignored base.
    let reseed = [
        "--noise-seed",
        "9223372036854775807",
        "--noise-fmax",
        "500meg",
        "--wave-grid",
        "uniform",
    ];
    success(named_run(&b, "reseed", &reseed));
    let mut changed = b.wave("reseed.zwf");
    assert_ne!(bits(&mut changed, "v(a.out)"), a);
    assert_ne!(bits(&mut changed, "v(b.out)"), other);
    let incompatible = named_run(
        &b,
        "bad-seed",
        &[&reseed[..], &["--restart", "event-uniform.ckpt"]].concat(),
    );
    assert!(!incompatible.status.success());
    assert!(String::from_utf8_lossy(&incompatible.stderr).contains("COSIM-RESTORE-DIVERGED"));
    for (name, expected) in [("a", a), ("b", other)] {
        b.put("map.json", &map(&[name]));
        success(run(name, &["--wave-grid", "uniform"]));
        assert_eq!(
            bits(
                &mut b.wave(&format!("{name}.zwf")),
                &format!("v({name}.out)")
            ),
            expected
        );
    }
    // Reorder only the island declarations. Pin slots stay fixed.
    b.put(
        "map.json",
        &combined.replace(r#""a":"a.sp","b":"b.sp""#, r#""b":"b.sp","a":"a.sp""#),
    );
    success(run("reverse", &["--wave-grid", "uniform"]));
    same_recordings(&b, "reverse", "event-uniform");

    b.put("map.json", &combined);
    b.put("b.sp", &rc.replace("1k", "2k"));
    let result = run(
        "wrong",
        &["--wave-grid", "uniform", "--restart", "event-uniform.ckpt"],
    );
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("COSIM-RESTORE-DIVERGED"));
    assert!(!b.0.join("wrong.zwf").exists() && !b.0.join("wrong.events").exists());
}

#[test]
fn structural_report_distinguishes_implicit_rails_from_probes() {
    let b = Bench::new();
    b.put("dut.sv", "module dut(input sense); endmodule");
    let deck = "two loads sharing supplies\nVdd vdd 0 1.2\nVss 0 vss 0.25\nRa vdd a 100\nRb vdd b 100\nRs b vss 100\n.tran 1p 8p";
    b.put("a.sp", deck);
    b.put(
        "b.sp",
        "ramped rail\nVdd 0 vdd PWL(0 -1 4p -1.2)\nRo out vdd 10\n.tran 1p 8p",
    );
    let map = r#"{"schema_version":3,"structure":{"islands":{"a":"a.sp","b":"b.sp"},"settings":{"vss":"a.vss"},"ports":{"a2d":[{"port":"sense","node":"a.a"}]}}}"#;
    b.put("map.json", map);
    let cold = success(named_run(&b, "cold", &[]));
    let report = success(named_run(&b, "inspect", &["--islands"]));
    assert!(!cold.contains("dc_boundaries="));
    assert!(
        report.contains("islands[a] components=2 dc_boundaries=2 vetoes=0"),
        "{report}"
    );
    assert!(report.contains(":v(vdd) branch=") && report.contains(":i(vdd) voltage=1.2"));
    assert!(report.contains(":v(vss) branch=") && report.contains(":i(vss) voltage=-0.25"));
    assert!(report.contains("islands[b] components=1 dc_boundaries=0 vetoes=1"));
    assert!(report.contains("TimeDependentSource"));
    same_recordings(&b, "cold", "inspect");
    let mut wave = b.wave("inspect.zwf");
    for (label, expected) in [("v(a.vdd)", 1.2), ("v(a.vss)", -0.25)] {
        let samples = column(&mut wave, label);
        assert!(!samples.is_empty() && samples.iter().all(|&v| (v - expected).abs() < 1e-12));
    }

    for origin in ["map", "scalar", "receiver", "jitter", "measure"] {
        b.put(
            "map.json",
            &match origin {
                "map" => map.replacen('{', r#"{"observe":{"probes":["a.vdd"]},"#, 1),
                "receiver" => map.replace("a.a", "a.vdd"),
                "jitter" => map.replacen(
                    '{',
                    r#"{"report":{"jitter":{"node":"a.vdd","period_ps":2}},"#,
                    1,
                ),
                _ => map.into(),
            },
        );
        if origin == "measure" {
            b.put("a.sp", &format!("{deck}\n.meas tran avg_i avg i(vdd)"));
        }
        let flags = if origin == "scalar" {
            &["--islands", "--probe", "v(a.vdd)"][..]
        } else {
            &["--islands"]
        };
        let report = success(named_run(&b, origin, flags));
        assert!(
            report.contains("islands[a] components=1 dc_boundaries=1 vetoes=1")
                && report.contains("Probed("),
            "{origin}: {report}"
        );
    }
}

#[test]
fn structural_report_joins_receiver_and_measurement_operands() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "module dut(input ratio, diff, independent); endmodule",
    );
    b.put(
        "one.sp",
        "observer couplings
Vdd vdd 0 1
Vhi hi 0 PWL(0 1 8p 0.9)
Vlo lo 0 PWL(0 0 8p 0.1)
Rp p 0 1k
Rn n 0 1k
Rm m 0 1k
Rs solo 0 1k
.tran 1p 8p
.meas tran delta avg v(n,m)
.meas tran delay trig v(m) val=1 rise=1 targ v(solo) val=1 rise=1
.end",
    );
    let map = r#"{"schema_version":3,"structure":{"islands":{"one":"one.sp"},"ports":{"a2d":[
        {"port":"ratio","node":"p","vdd":"hi","vss":"lo"},
        {"port":"diff","node":"n","ref_node":"p","vdiff_low":-0.1,"vdiff_high":0.1},
        {"port":"independent","node":"solo"}]}}}"#;
    b.put("map.json", map);
    for (tag, flags) in [
        ("bare", &["--islands"][..]),
        ("explicit", &["--islands", "report"]),
    ] {
        let report = success(named_run(&b, tag, flags));
        assert!(
            report.contains("islands[one] components=2 dc_boundaries=1 vetoes=2"),
            "{report}"
        );
        let components: Vec<_> = report
            .lines()
            .filter(|line| line.contains("component["))
            .collect();
        for label in ["v(hi)", "v(lo)", "v(p)", "v(n)", "v(m)"] {
            assert!(components[0].contains(label), "{report}");
        }
        assert!(components[1].ends_with(":v(solo)"), "{report}");
    }
    let invalid = named_run(&b, "bad-operand", &["--islands", "split"]);
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("unknown option split"));

    b.put(
        "map.json",
        &map.replacen(
            '{',
            r#"{"report":{"jitter":{"node":"one.m","ref_node":"one.solo","period_ps":2}},"#,
            1,
        ),
    );
    let report = success(named_run(&b, "jitter", &["--islands"]));
    assert!(
        report.contains("islands[one] components=1 dc_boundaries=1 vetoes=2"),
        "{report}"
    );

    b.put("dut.sv", "module dut(input ratio, independent); endmodule");
    let invalid = named_run(&b, "bad-sv", &["--islands", "report"]);
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("diff"));
    assert!(invalid.stdout.is_empty(), "{:?}", invalid.stdout);
}

#[test]
fn issue_2118_single_domain_only_loads_its_own_island() {
    let b = Bench::new();
    b.put(
        "core.sp",
        "core\nVdd vdd 0 1\nRn n 0 10k\n.tran 10p 1n\n.end",
    );
    b.put("io.sp", "io\nVdd vdd 0 3.3\nRn n 0 10k\n.tran 10p 1n\n.end");
    b.put(
        "dut.sv",
        "module dut(output c, p); assign c=1; assign p=1; endmodule",
    );
    let map = r#"{"schema_version":3,"structure":{
        "islands":{"core":"core.sp","io":"io.sp"},
        "domains":{"weak":{"vdd":"core.vdd","r_on":5000}},
        "settings":{"vdd":"vdd"},
        "ports":{"d2a":[{"port":"c","node":"core.n"},{"port":"p","node":"io.n"}]}}}"#;
    b.put("map.json", map);
    let run = |n: &str| {
        b.command(&[
            "cosim",
            "dut.sv",
            "--top",
            "dut",
            "--connect",
            "map.json",
            "--digital-backend",
            "icarus",
            "--threads",
            n,
            "--probe",
            "v(core.n),v(io.n)",
        ])
        .env("RAYON_NUM_THREADS", n)
        .output()
        .unwrap()
    };
    let serial = success(run("1"));
    let wave = b.bytes("cosim.zwf");
    assert_eq!(serial, success(run("4")));
    assert!(wave == b.bytes("cosim.zwf"));
    let mut trace = b.wave("cosim.zwf");
    for (node, supply, resistance) in [("v(core.n)", 1., 5000.), ("v(io.n)", 3.3, 50.)] {
        let expected = supply * 10000. / (10000. + resistance);
        assert!(
            (column(&mut trace, node)[0] - expected).abs() < 1e-12,
            "{serial}"
        );
    }

    // Without an explicit local supply, auto selection still has to fail.
    b.put("map.json", &map.replace(r#""settings":{"vdd":"vdd"},"#, ""));
    let out = run("1");
    assert_eq!(out.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&out.stderr)
        .contains("no compatible domain for vsup=auto for port p"));
}

#[test]
fn unqualified_domain_and_rule_rails_resolve_in_their_own_islands() {
    let b = Bench::new();
    b.put("core.sp", "core\nVdd vc 0 1\nVout out 0 0.9\n.tran 1p 10p");
    b.put("io.sp", "io\nVdd vi 0 2\nVout out 0 0.2\n.tran 1p 10p");
    b.put("dut.sv", "module dut(input a, b); endmodule");
    let map = r#"{"schema_version":3,"structure":{"islands":{"core":"core.sp","io":"io.sp"},
        "domains":{"logic":{"vdd":"vc","vss":"0"}},
        "rules":{"pad":{"vdd":"vi","vss":"0"}},"ports":{
        "a2d":[{"port":"a","node":"core.out","domain":"logic"},
               {"port":"b","node":"io.out","rule":"pad"}]}}}"#;
    let run = |map: &str| {
        b.put("map.json", map);
        b.run(&[
            "cosim",
            "--sv",
            "dut.sv",
            "--top",
            "dut",
            "--connect",
            "map.json",
        ])
    };
    success(run(map));
    let mut wave = b.wave("cosim.zwf");
    assert_eq!(column(&mut wave, "v(core.vc)")[0], 1.);
    assert_eq!(column(&mut wave, "v(io.vi)")[0], 2.);
    let out = run(&map.replace("io.out", "core.out"));
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("unknown analog node"));
}

#[test]
fn differential_probes_and_local_supplies_are_isolated_across_threads_and_restore() {
    let b = Bench::new();
    b.put(
        "core.sp",
        "core\nVdd rail 0 1\nVref ref 0 0.25\nVout out 0 PWL(0 0 12p 1)\n.tran 1p 12p",
    );
    b.put(
        "io.sp",
        "io\nVdd vdd 0 2\nVref ref 0 1.5\nRout rail 0 1k\n.tran 1p 12p",
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1ps
module dut(input sense, output reg drive);
initial begin drive=0; #4 drive=1; #5 drive=0; end
endmodule",
    );
    let map = r#"{"schema_version":3,"structure":{"islands":{"Core":"core.sp","IO":"io.sp"},"sample_ps":1,
        "domains":{"logic":{"vdd":"rail","vss":"0"}},"ports":{
        "a2d":[{"port":"sense","node":"Core.out","domain":"logic"}],
        "d2a":[{"port":"drive","node":"IO.rail"}]}},"observe":{
        "probes":["V(Core.ref)","v(Core.out,ref)"]}}"#;
    b.put("map.json", map);
    let flags = [
        "--probe",
        "V(Core.OUT, ref),v(IO.ref),v(0,IO.ref),V(Core.rail),d(drive)",
        "--wave-grid",
        "uniform",
    ];
    for (tag, extra) in [
        ("cold", &["--threads", "1"][..]),
        (
            "save",
            &["--threads", "20", "--save-at", "5ps", "--save-state", "cut"],
        ),
        ("resume", &["--threads", "20", "--restart", "cut"]),
    ] {
        let log = success(named_run(&b, tag, &[&flags[..], extra].concat()));
        for (name, expected) in [
            ("V(Core.OUT, ref)", 0.75),
            ("v(IO.ref)", 1.5),
            ("v(0,IO.ref)", -1.5),
            ("V(Core.rail)", 1.),
        ] {
            let value = log
                .lines()
                .filter_map(|line| line.split_once(" = "))
                .find(|(s, _)| *s == name)
                .unwrap()
                .1;
            assert_eq!(value.parse::<f64>().unwrap(), expected);
        }
    }
    same_recordings(&b, "cold", "save");
    same_recordings(&b, "cold", "resume");
    let mut wave = b.wave("cold.zwf");
    let out = column(&mut wave, "v(Core.out)");
    let reference = column(&mut wave, "v(Core.ref)");
    let diff = bits(&mut wave, "v(Core.out,ref)");
    assert_eq!(diff.len(), 13);
    assert_eq!(
        diff,
        out.iter()
            .zip(reference)
            .map(|(p, n)| (p - n).to_bits())
            .collect::<Vec<_>>()
    );
    assert!(column(&mut wave, "v(IO.rail)").iter().any(|x| *x > 1.));
    for bad in [
        "V(Core.out,IO.ref)",
        "v(Core.out,)",
        "V(Core.out,ref,0)",
        "V(,Core.out)",
    ] {
        let invalid = named_run(&b, "invalid", &["--probe", bad]);
        assert!(
            !invalid.status.success() && invalid.stdout.is_empty(),
            "{bad}"
        );
        assert!(!b.0.join("invalid.zwf").exists());
    }
    b.put(
        "map.json",
        &map.replace("IO.rail", "Core.rail").replace(
            "\"node\":\"Core.rail\"",
            "\"node\":\"Core.rail\",\"domain\":\"logic\"",
        ),
    );
    let bad = named_run(&b, "invalid", &[]);
    assert!(!bad.status.success() && String::from_utf8_lossy(&bad.stderr).contains("supply rail"));
}
