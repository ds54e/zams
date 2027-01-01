//! v0.6.0 SPICE-top lockstep and checkpoint matrix.
use super::{
    checkpoint::{parity, run},
    code, column, edges, json, success, vpi, Bench,
};

const DECK: &str = include_str!("spice_top.sp");

// ACMI infers the trial bus direction from the selected peer. In the
// all-SPICE case the peer only observes the conversion.
const LOGIC_MAP: &str = r#"{"schema_version":3,"structure":{
    "sample_ps":1,"settings":{ "low_ratio":0.48, "high_ratio":0.52, "rhi":50},"ports":{
    "acmi":[{"port":"trial","nodes":["b0","b1","b2"]},
            {"port":"cmp","node":"cmp"},{"port":"ready","node":"vdd"}]
}},"observe":{ "probes":["dac"]}}"#;

struct Case {
    config: &'static str,
    sv: &'static str,
    map: &'static str,
    gain: f64,
}

const ALL_SPICE: Case = Case {
    config: r#"{"views":{"top.Xctrl":"spice","top.Xdac":"spice"}}"#,
    sv: "module sar(input wire [2:0] trial, input wire cmp, ready); endmodule",
    map: LOGIC_MAP,
    gain: 1.0,
};

const SPICE_RTL: Case = Case {
    config: r#"{"views":{"top.Xctrl":"rtl","top.Xdac":"spice"}}"#,
    sv: include_str!("sar.sv"),
    map: LOGIC_MAP,
    gain: 0.99,
};

const SINGLE_SVRNM: Case = Case {
    config: r#"{"views":{"top.Xctrl":"spice","top.Xdac":"svrnm"}}"#,
    sv: "module sar(input wire [2:0] trial, input wire cmp, output real drive);
             always @* drive = trial * 0.125;
         endmodule",
    map: r#"{"schema_version":3,"structure":{"sample_ps":1,"settings":{ "low_ratio":0.48, "high_ratio":0.52},"ports":{
            "acmi":[{"port":"trial","nodes":["b0","b1","b2"]},
                    {"port":"cmp","node":"cmp"},{"port":"drive","node":"dac","r_ohm":10}]}}}"#,
    gain: 0.98,
};

impl Case {
    fn bench(&self) -> Bench {
        let b = Bench::new();
        b.put("dut.sp", DECK);
        b.put("reference.inc", include_str!("reference.inc"));
        b.put("views.json", self.config);
        b.put("dut.sv", self.sv);
        b.put("map.json", self.map);
        b
    }
}

const COMMON: &[&str] = &[
    "--config",
    "views.json",
    "--mode",
    "event",
    "--wave-grid",
    "uniform",
];

fn run_sv(b: &Bench, name: &str, threads: &str) -> String {
    let flags = [
        "--sync",
        "sv",
        "--digital-backend",
        "icarus",
        "--threads",
        threads,
    ];
    success(run(b, name, &[COMMON, &flags].concat()))
}

#[test]
fn all_spice_lockstep_and_checkpoint_parity() {
    matrix(ALL_SPICE, 21);
}

#[test]
fn spice_plus_rtl_lockstep_and_checkpoint_parity() {
    matrix(SPICE_RTL, 20);
}

#[test]
fn single_subblock_svrnm_lockstep_and_checkpoint_parity() {
    matrix(SINGLE_SVRNM, 21);
}

#[test]
fn v060_recheckpoint_before_settled_cut_publishes_no_recordings() {
    let b = SINGLE_SVRNM.bench();
    let save = ["--save-at", "19ps", "--save-state", "first.ckpt"];
    let out = run(&b, "saved", &[COMMON, &save].concat());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("saved cosim checkpoint at 21 ps"),
        "{out:?}"
    );
    success(out);
    let image = b.bytes("first.ckpt");

    // 20 ps follows the requested time, but precedes the actual exchange.
    let flags = [
        "--restart",
        "first.ckpt",
        "--save-at",
        "20ps",
        "--save-state",
        "rejected.ckpt",
        "--fst-out",
        "rejected.fst",
    ];
    let out = run(&b, "rejected", &[COMMON, &flags].concat());
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && err.contains("--save-at precedes the restored boundary"),
        "{err}"
    );
    for ext in ["ckpt", "zwf", "events", "fst"] {
        assert!(
            !b.0.join(format!("rejected.{ext}")).exists(),
            "published {ext}"
        );
    }
    assert!(
        b.bytes("first.ckpt") == image,
        "restore changed the original checkpoint"
    );
}

#[test]
fn v060_three_configs_ie_report_and_zero_ulp_thread_parity() {
    for (case, bus, last) in [
        (ALL_SPICE, "E2L", ("E2L", "ready", "vdd")),
        (SPICE_RTL, "L2E", ("E2L", "ready", "vdd")),
        (SINGLE_SVRNM, "E2L", ("R2E", "drive", "dac")),
    ] {
        let b = case.bench();
        let report = success(b.cosim(
            "dut.sp",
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
        let boundaries = parsed["summary"]["boundaries"].array();
        let ports: Vec<_> = boundaries
            .iter()
            .map(|row| {
                (
                    row["kind"].string(),
                    row["port"].string(),
                    row["node"].string(),
                )
            })
            .collect();
        assert_eq!(
            ports,
            [
                (bus, "trial[0]", "b0"),
                (bus, "trial[1]", "b1"),
                (bus, "trial[2]", "b2"),
                ("E2L", "cmp", "cmp"),
                last,
            ],
            "{}",
            case.config
        );
        if last.0 == "R2E" {
            assert_eq!(boundaries[4]["r_ohm"].number(), 10.);
        }
        assert!(!b.0.join("cosim.events").exists() && !b.0.join("cosim.zwf").exists());

        let cold = run_sv(&b, "cold", "1");
        check_conversion(&b, case.gain);
        // Compare the complete XWF2 and event bytes as well as trajectory hashes.
        parity(&b, "parallel", &run_sv(&b, "parallel", "20"), &cold);
        assert_eq!(b.bytes("dut.sp"), DECK.as_bytes());
    }
}

fn matrix(case: Case, cut: u64) {
    let b = case.bench();
    // Use the SV harness as an independent reference for socket lockstep.
    let cold = run_sv(&b, "cold", "1");
    check_conversion(&b, case.gain);
    success(b.run(&[
        "wave",
        "export",
        "cold.zwf",
        "--format",
        "fst",
        "--events",
        "cold.events",
        "--out",
        "cold.fst",
    ]));
    let expected_fst = b.bytes("cold.fst");
    // The FST header's end tick is the 48 ps transient stop in femtoseconds.
    assert_eq!(&expected_fst[17..25], &48_000u64.to_be_bytes());

    let peers = vpi::peers();
    for threads in ["1", "20"] {
        let mut checkpoint = None;
        let simulate = |name: &str, peer: &(&str, std::path::PathBuf), extra: &[&str]| {
            let fst = format!("{name}.fst");
            let flags = [
                "--sync",
                "vpi",
                "--threads",
                threads,
                "--digital-backend",
                peer.0,
                "--digital-bin",
                peer.1.to_str().unwrap(),
                "--fst-out",
                &fst,
            ];
            let out = run(&b, name, &[COMMON, &flags, extra].concat());
            let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
            let stdout = success(out);
            parity(&b, name, &stdout, &cold);
            assert!(
                b.bytes(&fst) == expected_fst,
                "{name}: FST differs from SV export"
            );
            (stdout, stderr)
        };
        for (i, writer) in peers.iter().enumerate() {
            let tag = format!("{}-{threads}", writer.0);
            simulate(&format!("cold-{tag}"), writer, &[]);

            // The first exchange after 19 ps captures the second trial.
            let image = format!("{tag}.ckpt");
            let (saved, stderr) = simulate(
                &format!("save-{tag}"),
                writer,
                &["--save-at", "19ps", "--save-state", &image],
            );
            // The analog phase starts at 20 ps and crosses the threshold just
            // afterward. The RTL transition lands directly on the 20 ps tick.

            assert!(
                stderr.contains(&format!("saved cosim checkpoint at {cut} ps")),
                "{tag}: {stderr}"
            );
            let bytes = b.bytes(&image);
            assert!(bytes.starts_with(b"ZAMSCOSIMCKP4sync=vpi\n"));
            // CKP4 records the producer even for a portable wire journal.
            let (common, digest) = super::ckp4::common(&bytes, writer.0);
            assert!(saved
                .lines()
                .any(|line| line.strip_prefix("branch.peer_sha256=") == Some(digest)));
            if let Some(expected) = &checkpoint {
                assert!(&common == expected, "{tag}: checkpoint differs");
            } else {
                checkpoint = Some(common);
            }

            let reader = &peers[(i + 1) % peers.len()];
            let (resumed, _) = simulate(
                &format!("restore-{tag}-on-{}", reader.0),
                reader,
                &["--restart", &image],
            );
            let count = |key| {
                resumed
                    .lines()
                    .find_map(|s| s.strip_prefix(key))
                    .unwrap()
                    .parse::<usize>()
                    .unwrap()
            };
            let replayed = count("exchanges_replay=");
            assert!(
                replayed > 0 && replayed + 1 < count("ipc_exchanges="),
                "{resumed}"
            );
        }
    }
    assert_eq!(b.bytes("dut.sp"), DECK.as_bytes());
}

fn check_conversion(b: &Bench, gain: f64) {
    let mut wave = b.wave("cold.zwf");
    assert_eq!(
        code(&mut wave, ["d(trial[0])", "d(trial[1])", "d(trial[2])"]),
        0b101
    );
    // The loaded DAC voltage distinguishes the three actual circuit views.
    let dac = column(&mut wave, "v(dac)");
    for (ps, trial) in [(5, 0.), (15, 4.), (25, 6.), (35, 5.), (45, 5.)] {
        assert!(
            (dac[ps] - gain * trial / 8.).abs() < 1e-10,
            "{ps} ps: {}",
            dac[ps]
        );
    }
    let crossings = edges(&b.bytes("cold.events"), "cmp");
    assert!(
        matches!(crossings.as_slice(), [(fall, 0), (rise, 1)] if *fall > 20. && *fall < 30. && *rise > 30. && *rise < 40.),
        "{crossings:?}"
    );
}
