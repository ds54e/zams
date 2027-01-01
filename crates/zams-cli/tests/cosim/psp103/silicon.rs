//! SG13G2 suites 3 and 4. Only Xcontrol changes view. The all-SPICE
//! peer observes the pins without driving anything into the circuit.
use crate::{checkpoint::parity, column, json, success, xezim, Bench};
use std::{env, fs};
use zams_osdi::OsdiLibrary;

struct Suite {
    deck: &'static str,
    map: &'static str,
    inputs: &'static [(&'static str, &'static str)],
    output: &'static str,
    peers: [&'static str; 3],
    cut: &'static str,
    check: fn(&Bench) -> Vec<f64>,
}

impl Suite {
    fn crossings(&self, b: &Bench, view: &str) {
        let report = success(b.cosim_top(
            "dut.sp",
            "chip",
            &[
                "--config",
                "views.json",
                "--digital-backend",
                "icarus",
                "--ie-report",
                "--json",
            ],
        ));
        let parsed = json::parse(&report);
        let boundaries = parsed["boundaries"].array();
        let mut actual: Vec<_> = boundaries
            .iter()
            .map(|row| {
                (
                    row["kind"].string(),
                    row["port"].string(),
                    row["node"].string(),
                )
            })
            .collect();
        let (sense, drive) = match view {
            "spice" => ("E2L", "E2L"),
            "rtl" => ("E2L", "L2E"),
            "svrnm" => ("E2R", "R2E"),
            _ => unreachable!(),
        };
        let mut expected = vec![(drive, self.output, self.output)];
        expected.extend(self.inputs.iter().map(|&(port, node)| (sense, port, node)));
        expected.sort_unstable();
        actual.sort_unstable();
        assert_eq!(actual, expected, "{view}: {report}");
    }

    fn run(self) {
        assert_eq!(env::var("ZAMS_REQUIRE_XEZIM").as_deref(), Ok("1"));
        env::var_os("XEZIM_BIN").expect("set XEZIM_BIN for cross-backend replay");
        let bin = xezim::binary().expect("required Xezim executable");
        let icarus = ("icarus", "iverilog");
        let xezim = ("xezim", bin.to_str().unwrap());
        let bundle =
            zams_api::clean_canonicalize(&zams_cli::env_compat::osdi_dir(None).unwrap()).unwrap();
        let osdi = bundle.join("osdi/psp103.osdi");
        assert!(osdi.is_file(), "missing {}", osdi.display());

        let b = Bench::new();
        let models = "ihp_sg13g2_lv_flat.mod";
        fs::copy(bundle.join("decks").join(models), b.0.join(models)).unwrap();
        let devices = include_str!("../../silicon_corpus/devices.inc");
        // Keep dependent and behavioral sources out of both the top and
        // the shared cell definitions, including the SPICE view of Xcontrol.
        for line in self.deck.lines().skip(1).chain(devices.lines()) {
            assert!(
                !line
                    .trim_start()
                    .starts_with(['E', 'e', 'B', 'b', 'G', 'g', 'H', 'h']),
                "{line}"
            );
        }
        b.put("devices.inc", devices);
        b.put("dut.sp", self.deck);
        b.put("map.json", self.map);
        let digest = || OsdiLibrary::file_sha256(&b.0.join("dut.sp")).unwrap();
        let immutable = digest();
        let mut traces: Vec<Vec<f64>> = Vec::new();
        for (view, sv) in ["spice", "rtl", "svrnm"].into_iter().zip(self.peers) {
            b.put(
                "views.json",
                &format!(
                    r#"{{"views":{{"top.Xcontrol":"{view}"}},"ie_cards":{{"*":{{"vsup":1.2}}}}}}"#
                ),
            );
            b.put("dut.sv", sv);
            self.crossings(&b, view);
            let run = |id: &str, threads: &str, (backend, exe): (&str, &str), extra: &[&str]| {
                let opts = [
                    "--config",
                    "views.json",
                    "--osdi",
                    osdi.to_str().unwrap(),
                    "--mode",
                    "event",
                    "--sync",
                    "vpi",
                    "--wave-grid",
                    "uniform",
                    "--digital-backend",
                    backend,
                    "--digital-bin",
                    exe,
                    "--threads",
                    threads,
                ];
                let stdout = b.recording("dut.sp", "chip", id, &[&opts[..], extra].concat());
                assert_eq!(digest(), immutable, "{view} {id}: top deck changed");
                stdout
            };

            let cold = run("cold", "1", icarus, &[]);
            let trace = (self.check)(&b);
            assert!(
                trace.iter().all(|v| v.is_finite()),
                "{view}: invalid voltage"
            );
            for other in &traces {
                assert_eq!(other.len(), trace.len());
                assert!(
                    trace.iter().zip(other).any(|(a, b)| (a - b).abs() > 0.002),
                    "{view}: no distinct electrical response above 2 mV"
                );
            }
            traces.push(trace);
            // parity compares the full lossless XWF2 and event bytes, including
            // the replayed prefix, as well as the committed trajectory hash.
            for threads in ["1", "20"] {
                for writer in [icarus, xezim] {
                    let reader = writer;
                    let tag = format!("{view}-{}-{threads}", writer.0);
                    if writer != icarus || threads != "1" {
                        parity(&b, &tag, &run(&tag, threads, writer, &[]), &cold);
                    }
                    let save = format!("save-{tag}");
                    let image = format!("{tag}.ckpt");
                    let saved = run(
                        &save,
                        threads,
                        writer,
                        &[
                            "--save-at",
                            &format!("{}ps", self.cut),
                            "--save-state",
                            &image,
                        ],
                    );
                    parity(&b, &save, &saved, &cold);
                    let restore = format!("restore-{tag}-on-{}", reader.0);
                    let resumed = run(&restore, threads, reader, &["--restart", &image]);
                    parity(&b, &restore, &resumed, &cold);
                    let count = |key| {
                        resumed
                            .lines()
                            .find_map(|line| line.strip_prefix(key))
                            .unwrap()
                            .parse::<usize>()
                            .unwrap()
                    };
                    let replayed = count("exchanges_replay=");
                    assert!(
                        replayed > 0 && replayed + 1 < count("ipc_exchanges="),
                        "{restore}: {resumed}"
                    );
                }
            }
            // The parity helper uses the same cold reference names per view.
            for ext in ["events", "zwf"] {
                fs::rename(
                    b.0.join(format!("cold.{ext}")),
                    b.0.join(format!("cold-{view}.{ext}")),
                )
                .unwrap();
            }
        }
    }
}

#[test]
#[ignore = "requires third_party/osdi with SG13G2 PSP103, Icarus, XEZIM_BIN and ZAMS_REQUIRE_XEZIM=1"]
fn psp103_dual_ldo_three_configs() {
    Suite {
        deck: include_str!("dual_ldo.sp"),
        map: r#"{"schema_version":3,"structure":{"sample_ps":1,"settings":{"low_ratio":0.4,"high_ratio":0.5},"ports":{
                 "acmi":[{"port":"request","node":"request"},{"port":"load","node":"load"}]}},"observe":{"probes":["main","aux"]}}"#,
        inputs: &[("request", "request")],
        output: "load",
        peers: [
            "module chip(input wire request, load); endmodule",
            "module chip(input wire request, output wire load); assign load = request; endmodule",
            "module chip(input real request, output real load); always @* load = 0.85 * request; endmodule",
        ],
        cut: "250",
        check: |b| {
            let mut wave = b.wave("cold.zwf");
            let main = column(&mut wave, "v(main)");
            let aux = column(&mut wave, "v(aux)");
            assert_eq!(main.len(), 1201);
            assert!((0.85..0.91).contains(&main[0]));
            assert!(aux.iter().all(|v| (v - 0.78).abs() < 0.01));
            for start in [0, 600] {
                // Droop under the switched load followed by recovery.
                let low = main[start + 400];
                assert!(low < main[start + 100] - 0.05 && low > 0.70);
                assert!(main[start + 600] > low + 0.04);
            }
            main
        },
    }.run();
}

#[test]
#[ignore = "requires third_party/osdi with SG13G2 PSP103, Icarus, XEZIM_BIN and ZAMS_REQUIRE_XEZIM=1"]
fn psp103_charge_pump_pll_three_configs() {
    Suite {
        deck: include_str!("charge_pump_pll.sp"),
        map: r#"{"schema_version":3,"structure":{"sample_ps":1,"settings":{"low_ratio":0.4,"high_ratio":0.5},"ports":{
                 "acmi":[{"port":"refclk","node":"ref"},{"port":"feedback","node":"feedback"},
                         {"port":"phase","node":"phase"}]}},"observe":{"probes":["ctrl","rail"]}}"#,
        inputs: &[("refclk", "ref"), ("feedback", "feedback")],
        output: "phase",
        peers: [
            "module chip(input wire refclk, feedback, phase); endmodule",
            "module chip(input wire refclk, feedback, output wire phase);
                assign phase = refclk ^ feedback; endmodule",
            "module chip(input real refclk, feedback, output real phase);
                always @* phase = ((refclk > 0.55) != (feedback > 0.55)) ? 1.05 : 0.05;
             endmodule",
        ],
        cut: "1800",
        check: |b| {
            let mut wave = b.wave("cold.zwf");
            let ctrl = column(&mut wave, "v(ctrl)");
            assert_eq!(ctrl.len(), 5601);
            assert!(ctrl.iter().all(|v| (0.1..0.4).contains(v)));
            assert!(ctrl.iter().any(|&v| v > 0.30) && ctrl.iter().any(|&v| v < 0.23));
            let fb = column(&mut wave, "v(feedback)");
            let rises: Vec<_> = fb
                .windows(2)
                .enumerate()
                .filter_map(|(i, v)| (v[0] < 0.6 && v[1] >= 0.6).then_some(i + 1))
                .collect();
            assert_eq!(rises.len(), 9, "{rises:?}");
            // The initially slow ring converges to the 560 ps reference.
            assert!(rises[1] - rises[0] > 580, "{rises:?}");
            for pair in rises.windows(2).rev().take(2) {
                assert!((pair[1] - pair[0]).abs_diff(560) <= 5, "{rises:?}");
            }
            ctrl
        },
    }
    .run();
}
