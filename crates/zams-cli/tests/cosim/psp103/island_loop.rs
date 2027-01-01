//! Multi-rate closed loop and an independent one-deck replay of its load changes.
use super::{column, edges, render_deck, success, Bench};
use crate::xezim;
use std::{fmt::Write, path::Path};

fn run(b: &Bench, tag: &str, osdi: &Path, threads: &str, grid: &str, opts: &[&str]) -> String {
    let wave = format!("{tag}.zwf");
    let events = format!("{tag}.events");
    let mut args = vec![
        "cosim",
        "--osdi",
        osdi.to_str().unwrap(),
        "--sv",
        "dut.sv",
        "--top",
        "island_loop",
        "--connect",
        "map.json",
        "--threads",
        threads,
        "--wave-grid",
        grid,
        "--wave-out",
        &wave,
        "--event-log",
        &events,
    ];
    args.extend_from_slice(opts);
    success(b.run(&args))
}

fn metric<'a>(report: &'a str, key: &str) -> &'a str {
    report
        .lines()
        .find_map(|l| {
            let (name, value) = l.split_once('=')?;
            (name == key).then_some(value)
        })
        .unwrap_or_else(|| panic!("missing {key} in {report}"))
}

fn count(report: &str, key: &str) -> u64 {
    metric(report, key).parse().unwrap()
}

fn parity(b: &Bench, tag: &str, report: &str, baseline: &str, cold: &str) {
    for key in [
        "committed_trajectory_hash",
        "event_log_hash",
        "island[ldo].accepted_steps",
        "island[vco].accepted_steps",
        "cross_island_rollbacks",
        "rollback_count",
    ] {
        assert_eq!(metric(report, key), metric(baseline, key), "{tag} {key}");
    }
    for ext in ["zwf", "events"] {
        assert!(
            b.bytes(&format!("{tag}.{ext}")) == b.bytes(&format!("{cold}.{ext}")),
            "{tag}.{ext}"
        );
    }
}

// Only integer-tick D2A changes enter the replay DUT. The LDO starts at DC
// and independently determines its mesh, voltages and power-good crossings.
fn isolated_replay(b: &Bench, osdi: &Path, baseline: &str) {
    let log = String::from_utf8(b.bytes("uniform.events")).unwrap();
    let mut last = 0;
    let mut sv = String::from(
        "`timescale 1ps/1ps\nmodule island_loop(input good, output reg load); initial begin\n",
    );
    let mut load_edges = Vec::new();
    for line in log.lines() {
        let fields: Vec<_> = line.split('\t').collect();
        if fields[1..3] == ["d2a", "load"] {
            let (tick, frac) = fields[0].split_once('.').unwrap();
            assert_eq!(frac, "0000000000000000");
            let tick: u64 = tick.parse().unwrap();
            writeln!(sv, "#{} load = 1'b{};", tick - last, fields[3]).unwrap();
            load_edges.push((tick, fields[3]));
            last = tick;
        }
    }
    sv.push_str("end endmodule");
    // Verify the stimulus actually exercised both feedback paths. The divider
    // applies load on a ring edge and each droop releases it on the next rise.
    let rises: Vec<_> = edges(log.as_bytes(), "feedback")
        .into_iter()
        .filter_map(|(t, bit)| (bit == 1).then_some(t.ceil() as u64))
        .collect();
    let good = edges(log.as_bytes(), "good");
    assert!(rises.len() >= 12);
    assert_eq!(
        load_edges.iter().map(|e| e.1).collect::<Vec<_>>(),
        ["0", "1", "0", "1", "0"]
    );
    assert_eq!(good.iter().map(|e| e.1).collect::<Vec<_>>(), [0, 1, 0]);
    for (edges, droop) in load_edges[1..]
        .as_chunks::<2>()
        .0
        .iter()
        .zip([good[0].0, good[2].0])
    {
        assert!(rises.contains(&edges[0].0) && (edges[0].0 as f64) < droop);
        assert_eq!(
            rises.iter().copied().find(|&t| t as f64 >= droop),
            Some(edges[1].0)
        );
    }

    b.put("dut.sv", &sv);
    b.put("map.json", r#"{"schema_version":3,"structure":{"islands":{"ldo":"ldo.sp"},"sample_ps":5,"ports":{
        "d2a":[{"port":"load","node":"ldo.load"}],
        "a2d":[{"port":"good","node":"ldo.out","ref_node":"ref","vdiff_low":-0.02,"vdiff_high":-0.005}]}},"observe":{
        "probes":["ldo.gate"]}}"#);
    let report = run(b, "isolated", osdi, "1", "uniform", &[]);
    let key = "island[ldo].accepted_steps";
    assert_eq!(count(&report, key), count(baseline, key));
    assert_eq!(
        String::from_utf8(b.bytes("isolated.events"))
            .unwrap()
            .lines()
            .collect::<Vec<_>>(),
        log.lines()
            .filter(|l| matches!(l.split('\t').nth(2), Some("load" | "good")))
            .collect::<Vec<_>>()
    );
    let mut coupled = b.wave("uniform.zwf");
    let feedback = column(&mut coupled, "d(feedback)");
    let good = column(&mut coupled, "d(good)");
    let up = column(&mut coupled, "d(up)");
    let down = column(&mut coupled, "d(down)");
    assert!(up.contains(&1.) && down.contains(&1.));
    for i in 0..feedback.len() {
        assert_eq!(up[i], feedback[i] * good[i]);
        assert_eq!(down[i], feedback[i] * (1. - good[i]));
    }
    let mut solo = b.wave("isolated.zwf");
    assert_eq!(solo.rows(), 1401);
    for label in solo.labels().to_vec() {
        let a = column(&mut coupled, &label);
        let s = column(&mut solo, &label);
        assert!(
            a.iter()
                .map(|v| v.to_bits())
                .eq(s.iter().map(|v| v.to_bits())),
            "isolated {label}"
        );
    }
    println!(
        "accepted steps: VCO {}, LDO {}, isolated LDO {}; cross-island rollbacks {}",
        metric(baseline, "island[vco].accepted_steps"),
        metric(baseline, key),
        metric(&report, key),
        metric(baseline, "cross_island_rollbacks")
    );
}

#[test]
#[ignore = "requires third_party/osdi with SG13G2 PSP103 and Xezim"]
fn psp103_ring_vco_pass_ldo_islands() {
    let b = Bench::new();
    let bundle =
        zams_api::clean_canonicalize(&zams_cli::env_compat::osdi_dir(None).unwrap()).unwrap();
    let osdi = bundle.join("osdi/psp103.osdi");
    render_deck(&b, &bundle, "pll", "dut.sp");
    render_deck(&b, &bundle, "island_ldo", "ldo.sp");
    b.put("dut.sv", include_str!("island_loop.sv"));
    b.put("map.json", include_str!("island_loop.json"));
    let exe = xezim::binary().expect("set XEZIM_BIN for the cross-backend silicon test");
    let xezim = [
        "--digital-backend",
        "xezim",
        "--digital-bin",
        exe.to_str().unwrap(),
    ];
    for (grid, target) in [("adaptive", "1650"), ("uniform", "3200")] {
        let baseline = run(&b, grid, &osdi, "1", grid, &[]);
        let slow = count(&baseline, "island[ldo].accepted_steps");
        assert!(slow > 0 && count(&baseline, "island[vco].accepted_steps") > 10 * slow);
        assert!(count(&baseline, "island[vco].rollback_count") > 0);
        assert!(count(&baseline, "island[ldo].rollback_count") > 0);
        assert_eq!(count(&baseline, "cross_island_rollbacks"), 0);

        for workers in ["1", "20"] {
            let image = format!("{grid}-{workers}.ckpt");
            let save = [
                "--save-at",
                &format!("{}ps", target),
                "--save-state",
                &image,
            ];
            let restore = ["--restart", &image];
            // Opposite directions exercise a fresh SV process across backends.
            let (writer, reader) = if workers == "1" {
                (&[][..], &xezim[..])
            } else {
                (&xezim[..], &[][..])
            };
            for (phase, args) in [
                ("save", [writer, &save].concat()),
                ("restore", [reader, &restore].concat()),
                ("cold", reader.to_vec()),
            ] {
                let tag = format!("{grid}-{phase}-{workers}");
                let report = run(&b, &tag, &osdi, workers, grid, &args);
                parity(&b, &tag, &report, &baseline, grid);
            }
        }
        if grid == "uniform" {
            isolated_replay(&b, &osdi, &baseline);
        }
    }
}
