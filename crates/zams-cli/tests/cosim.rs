use std::{
    fs::{self, File},
    path::PathBuf,
    process::{Command, Output},
};
use zams_cli::xwf2::Reader;

#[cfg(unix)]
#[path = "support/executable.rs"]
mod executable;

#[path = "support/test_dir.rs"]
mod test_dir;

#[path = "support/xezim.rs"]
mod xezim;

struct Bench(PathBuf);
impl Bench {
    fn new() -> Self {
        Self(test_dir::create("zams cosim"))
    }
    fn put(&self, name: &str, text: &str) {
        fs::write(self.0.join(name), text).unwrap()
    }
    fn run(&self, args: &[&str]) -> Output {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0).args(args);
        for key in [
            "ZAMS_SV_BACKEND",
            "XEZIM_SV_BACKEND",
            "ZAMS_SV_BIN",
            "XEZIM_SV_BIN",
            "XEZIM_BIN",
        ] {
            cmd.env_remove(key);
        }
        cmd.output().unwrap()
    }
    fn cosim(&self, circuit: &str, extra: &[&str]) -> Output {
        self.cosim_top(circuit, "sar", extra)
    }
    fn cosim_top(&self, circuit: &str, top: &str, extra: &[&str]) -> Output {
        self.run(
            &[
                &[
                    "cosim",
                    "--netlist",
                    circuit,
                    "--sv",
                    "dut.sv",
                    "--top",
                    top,
                    "--connect",
                    "map.json",
                ][..],
                extra,
            ]
            .concat(),
        )
    }
    fn recording(&self, deck: &str, top: &str, id: &str, options: &[&str]) -> String {
        success(self.recording_output(deck, top, id, options))
    }
    fn recording_output(&self, deck: &str, top: &str, id: &str, options: &[&str]) -> Output {
        let wave = format!("{id}.xwf2");
        let events = format!("{id}.events");
        let paths = ["--wave", &wave, "--event-log", &events];
        self.cosim_top(deck, top, &[options, &paths].concat())
    }
    fn bytes(&self, file: &str) -> Vec<u8> {
        fs::read(self.0.join(file)).unwrap()
    }
    fn wave(&self, file: &str) -> Reader<File> {
        Reader::open(File::open(self.0.join(file)).unwrap()).unwrap()
    }
}
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
fn success(out: Output) -> String {
    assert!(
        out.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}
fn column(wave: &mut Reader<File>, label: &str) -> Vec<f64> {
    let i = wave.labels().iter().position(|l| l == label).unwrap();
    wave.samples(i, 0..wave.rows()).unwrap()
}
fn code(wave: &mut Reader<File>, labels: [&str; 3]) -> u8 {
    labels
        .iter()
        .enumerate()
        .map(|(i, label)| {
            let v = *column(wave, label).last().unwrap();
            assert!(v == 0. || v == 1.);
            (v as u8) << i
        })
        .sum()
}
fn edges(log: &[u8], port: &str) -> Vec<(f64, u8)> {
    std::str::from_utf8(log)
        .unwrap()
        .lines()
        .filter_map(|line| {
            let fields: Vec<_> = line.split('\t').collect();
            let (ps, frac) = fields[0].split_once('.').unwrap();
            let t = ps.parse::<f64>().unwrap()
                + u64::from_str_radix(frac, 16).unwrap() as f64 * 2f64.powi(-64);
            (t > 0. && fields[1] == "a2d" && fields[2] == port)
                .then(|| (t, fields[3].parse().unwrap()))
        })
        .collect()
}

#[test]
fn xezim_lookup_prefers_configuration_then_path_then_workspace_release() {
    use std::path::Path;
    use zams_cli::env_compat::executable_path;

    let b = Bench::new();
    let manifest = b.0.join("crates/zams-cli");
    let release = executable_path(b.0.join("xezim/target/release/xezim"));
    fs::create_dir_all(&manifest).unwrap();
    fs::create_dir_all(release.parent().unwrap()).unwrap();
    fs::write(&release, []).unwrap();
    let bin = b.0.join("bin");
    fs::create_dir(&bin).unwrap();
    let resolve = |configured| xezim::locate(configured, bin.as_os_str(), &manifest);
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        fs::set_permissions(&release, fs::Permissions::from_mode(0o644)).unwrap();
        assert_eq!(resolve(None), None);
        fs::set_permissions(&release, fs::Permissions::from_mode(0o755)).unwrap();
    }
    assert_eq!(resolve(None), Some(release.clone()));
    let worktree = b.0.join("worktrees/wt-test/crates/zams-cli");
    assert_eq!(
        xezim::locate(None, bin.as_os_str(), &worktree),
        Some(release.clone())
    );
    assert_eq!(
        xezim::locate(None, bin.as_os_str(), &worktree.join("deeper")),
        None
    );
    let on_path = executable_path(bin.join("xezim"));
    fs::copy(&release, &on_path).unwrap();
    assert_eq!(resolve(None), Some(on_path.clone()));
    assert_eq!(resolve(Some(Path::new("xezim"))), Some(on_path));
    assert_eq!(resolve(Some(&release)), Some(release.clone()));
    assert_eq!(resolve(Some(Path::new("missing"))), None);
}

#[test]
fn sar_matches_pure_analog_decisions_and_crossings_and_replays_bit_exactly() {
    let b = Bench::new();
    b.put("dut.sv", include_str!("cosim/sar.sv"));
    b.put("map.json", include_str!("cosim/map.json"));
    for (vin, expected) in [("0.68", 5), ("0.32", 2)] {
        let deck = include_str!("cosim/sar.cir").replace("0.68", vin);
        b.put("sar.cir", &deck);
        // The reference determines each retained DAC bit from the analog input
        // and prior retained bits. It consumes no SV outputs or event log.
        b.put(
            "reference.cir",
            &deck.replace(
                ".end",
                &format!("{}\n.end", include_str!("cosim/reference.inc")),
            ),
        );
        success(b.run(&[
            "sim",
            "--netlist",
            "reference.cir",
            "--probe",
            "v(cmp),v(b0),v(b1),v(b2)",
            "--wave-out",
            "reference.xwf2",
        ]));
        let mut reference = b.wave("reference.xwf2");
        let reference_code = code(&mut reference, ["v(b0)", "v(b1)", "v(b2)"]);
        assert_eq!(reference_code, expected);
        let times = column(&mut reference, "time_s");
        let values = column(&mut reference, "v(cmp)");
        let mut high = values[0] >= 0.52;
        let mut crossings = vec![];
        for (t, v) in times.windows(2).zip(values.windows(2)) {
            let threshold = if high { 0.48 } else { 0.52 };
            if (high && v[1] <= threshold) || (!high && v[1] >= threshold) {
                high = !high;
                let at = t[0] + (t[1] - t[0]) * (threshold - v[0]) / (v[1] - v[0]);
                crossings.push((at * 1e12, u8::from(high)));
            }
        }
        assert!(crossings.len() >= 2);
        let mut baseline = None;
        for (run, threads) in ["1", "1", "20", "20"].into_iter().enumerate() {
            let wave_path = format!("sar-{vin}-{run}.xwf2");
            let event_path = format!("sar-{vin}-{run}.events");
            let out = success(b.cosim(
                "sar.cir",
                &[
                    "--sv-backend",
                    "icarus",
                    "--threads",
                    threads,
                    "--wave-out",
                    &wave_path,
                    "--event-log",
                    &event_path,
                ],
            ));
            let log = b.bytes(&event_path);
            let hash = zams_solve::fnv1a(zams_solve::FNV_OFFSET, &log);
            assert!(out
                .lines()
                .any(|l| l == format!("event_log_hash={hash:016x}")));
            assert!(out.contains(&format!("SAR code {reference_code:03b}")));
            let mut wave = b.wave(&wave_path);
            assert_eq!(
                code(&mut wave, ["d(trial[0])", "d(trial[1])", "d(trial[2])"]),
                reference_code
            );
            let sample_times = column(&mut wave, "time_s");
            let sampled: Vec<_> = column(&mut wave, "d(cmp)")
                .windows(2)
                .zip(&sample_times[1..])
                .filter(|(bits, _)| bits[0] != bits[1])
                .map(|(bits, t)| (t * 1e12, bits[1] as u8))
                .collect();
            assert_eq!(sampled.len(), crossings.len());
            for ((tm, bit), &(ta, expected_bit)) in sampled.into_iter().zip(&crossings) {
                assert_eq!(bit, expected_bit);
                assert!((tm - ta).abs() <= 1., "sampled {tm} vs {ta} ps");
            }
            let mixed = edges(&log, "cmp");
            assert_eq!(mixed.len(), crossings.len());
            for ((tm, bit), &(ta, expected_bit)) in mixed.into_iter().zip(&crossings) {
                assert_eq!(bit, expected_bit);
                assert!((tm - ta).abs() <= 1., "{tm} vs {ta} ps");
            }
            let recording = (log, b.bytes(&wave_path));
            assert_eq!(
                baseline.get_or_insert_with(|| recording.clone()),
                &recording
            );
        }
    }
}

#[test]
fn spectre_supply_droop_hysteresis_and_four_state_drives() {
    let b = Bench::new();
    b.put(
        "rails.scs",
        "simulator lang=spectre
Vdd (dd 0) vsource type=pwl file=\"supply.pwl\"
Vss (ss 0) vsource dc=0.2
Vpad (fixed 0) vsource dc=0.85
Rpull (dd pin) resistor r=1000
run tran stop=22p step=1p",
    );
    b.put("supply.pwl", "0 2.2\n10p 1.2\n20p 2.2\n");
    b.put("map.json",r#"{"sample_ps":4,"vdd":"dd","vss":"ss","low_ratio":0.4,"high_ratio":0.5,"rhi":40,"rlo":80,"rz":1000000,
      "a2d":[{"port":"cmp","node":"fixed"}],"d2a":[{"port":"pin","node":"pin"}]}"#);
    b.put(
        "dut.sv",
        "`timescale 1ps/1ps
module sar(input wire cmp, output reg pin);
initial begin pin=1'bx; #4 pin=1'bz; #4 pin=1; #4 pin=0; end
endmodule",
    );
    success(b.cosim("rails.scs", &["--wave-grid", "uniform"]));
    let mut w = b.wave("cosim.xwf2");
    assert_eq!(column(&mut w, "d(cmp)"), [0., 0., 1., 1., 1., 0., 0.]);
    assert_eq!(column(&mut w, "d(pin)"), [2., 3., 1., 0., 0., 0., 0.]);
    let dd = column(&mut w, "v(dd)");
    let pad = column(&mut w, "v(pin)");
    for i in 0..pad.len() {
        let (up, down) = match i {
            0 => (1. / 40., 1. / 80.),
            1 => (0., 1e-6),
            2 => (1. / 40., 0.),
            _ => (0., 1. / 80.),
        };
        let ideal = ((up + 0.001) * dd[i] + down * 0.2) / (up + 0.001 + down);
        assert!(
            (ideal - pad[i]).abs() < 1e-8,
            "sample {i}: {ideal} vs {}",
            pad[i]
        );
    }
    let edge = edges(&b.bytes("cosim.events"), "cmp");
    assert_eq!(edge.len(), 2);
    for ((time, bit), (t, b)) in edge.into_iter().zip([(7., 1), (16.25, 0)]) {
        assert_eq!(bit, b);
        assert!((time - t).abs() < 1e-6);
    }
    assert!((*column(&mut w, "time_s").last().unwrap() - 22e-12).abs() < 1e-25);
}

#[test]
fn wide_four_state_reply_and_nonblocking_sample_order() {
    let b = Bench::new();
    b.put(
        "wide.cir",
        "wide bus\nVdd vdd 0 1\nVmid mid 0 0.5\nRload q 0 1k\n.tran 1p 4p\n.end",
    );
    let mut nodes = vec!["\"0\""; 65];
    nodes[0] = "\"vdd\"";
    nodes[1] = "\"mid\"";
    nodes[64] = "\"vdd\"";
    b.put(
        "map.json",
        &format!(
            r#"{{"a2d":[{{"port":"sense","nodes":[{}]}}],"d2a":[{{"port":"q","node":"q"}}]}}"#,
            nodes.join(",")
        ),
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input wire [64:0] sense, output reg q);
initial begin
    q = 0;
    #1 q <= (sense === {1'b1, 62'b0, 2'bx1});
    #1.25 q = 0;
    #0.25 q = 1;
end
endmodule",
    );
    success(b.cosim("wide.cir", &["--wave-grid", "uniform"]));
    let mut wave = b.wave("cosim.xwf2");
    assert_eq!(column(&mut wave, "d(q)"), [0., 1., 1., 1., 1.]);
    assert_eq!(column(&mut wave, "d(sense[1])"), [2.; 5]);
}

#[test]
fn rejects_bad_maps_unsupported_backends_and_incomplete_sessions() {
    let b = Bench::new();
    b.put("sar.cir", include_str!("cosim/sar.cir"));
    b.put("dut.sv", include_str!("cosim/sar.sv"));
    let map = include_str!("cosim/map.json");
    for bad in [
        map.replace("b0", "typo"),
        map.replace("0.48", "0.9"),
        map.replace("\"vdd\":", "\"vdd\":\"vdd\", \"vdd\":"),
        map.replace("ready", "bad.name"),
        map.replace(", \"b2\"", ""),
    ] {
        b.put("map.json", &bad);
        assert!(!b.cosim("sar.cir", &[]).status.success());
    }
    b.put("map.json", map);
    for backend in ["auto", "verilator"] {
        let out = b.cosim("sar.cir", &["--sv-backend", backend]);
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("unsupported SV backend"));
    }
    b.put(
        "dut.sv",
        "module sar(input cmp, ready, output [2:0] trial); initial $finish; endmodule",
    );
    let out = b.cosim("sar.cir", &[]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("before exchange"));
    assert!(!b.0.join("cosim.xwf2").exists());
    assert!(!b.0.join("cosim.events").exists());
}

fn inverter(b: &Bench) {
    b.put(
        "inverter.cir",
        "inverter\nVdd vdd 0 1\nVin input 0 PWL(0 0 1p 0 2p 1)\nRload pad 0 1k\n.tran 1p 3p\n.end",
    );
    b.put("map.json", r#"{"a2d":[{"port":"cmp","node":"input"},{"port":"rail","node":"VDD"},{"port":"zero","node":"gnd"}],"d2a":[{"port":"drv","node":"pad"}]}"#);
    b.put("dut.sv", "`timescale 1ps/1fs\nmodule sar(input cmp,rail,zero, output drv); assign drv = ~cmp; initial $write(\"DUT startup\"); endmodule");
}

#[cfg(unix)]
#[test]
fn closed_reply_pipe_reports_the_unfinished_exchange() {
    use std::os::unix::fs::PermissionsExt;
    let b = Bench::new();
    inverter(&b);
    // Close stdin before announcing the frame so the reply must get EPIPE.
    for script in [
        "#!/bin/sh\nexec 0<&-\necho 'ZAMS_COSIM 0'\n",
        "#!/bin/sh\necho 'ZAMS_COSIM 0'\nread -r senses\nexec 0<&-\necho 'ZAMS_COSIM 0 0'\n",
    ] {
        b.put("backend", script);
        fs::set_permissions(b.0.join("backend"), fs::Permissions::from_mode(0o700)).unwrap();
        let out = b.cosim(
            "inverter.cir",
            &["--sv-backend", "cmd", "--sv-bin", "./backend"],
        );
        assert!(!out.status.success());
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(err.contains("SV stopped before exchange at 0 ps"), "{err}");
        assert!(!b.0.join("cosim.xwf2").exists());
        assert!(!b.0.join("cosim.events").exists());
    }
}

#[cfg(unix)]
#[test]
fn vpi_v1_loopback_fst_matches_repeated_wave_exports() {
    let b = Bench::new();
    inverter(&b);
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input cmp,rail,zero, output drv);
    assign drv = cmp;
endmodule",
    );
    for id in ["first", "second"] {
        let live = format!("{id}.fst");
        b.recording(
            "inverter.cir",
            "sar",
            id,
            &[
                "--sv-backend",
                "icarus",
                "--sync",
                "vpi",
                "--mode",
                "sampled",
                "--wave-grid",
                "uniform",
                "--fst-out",
                &live,
            ],
        );
        let wave = format!("{id}.xwf2");
        let events = format!("{id}.events");
        let mut recording = b.wave(&wave);
        assert_eq!(column(&mut recording, "d(cmp)"), [0., 0., 1., 1.]);
        assert_eq!(column(&mut recording, "d(drv)"), [0., 0., 1., 1.]);
        let pad = column(&mut recording, "v(pad)");
        assert!(pad[0] < 0.1 && pad[3] > 0.9);
        assert!(!b.bytes(&events).is_empty());
        let offline = format!("{id}-export.fst");
        success(b.run(&[
            "wave", "export", &wave, "--format", "fst", "--events", &events, "--out", &offline,
        ]));
        let bytes = b.bytes(&live);
        // The FST header stores the first and last ticks in femtoseconds.
        assert_eq!(&bytes[9..17], &0u64.to_be_bytes());
        assert_eq!(&bytes[17..25], &3000u64.to_be_bytes());
        assert_eq!(bytes[73] as i8, -15);
        assert_eq!(bytes, b.bytes(&offline));
    }
    for ext in ["xwf2", "events", "fst"] {
        assert_eq!(
            b.bytes(&format!("first.{ext}")),
            b.bytes(&format!("second.{ext}"))
        );
    }
}

#[test]
fn cosim_fst_preserves_wire_and_eenet_pulses_between_xwf2_samples() {
    use std::io::Cursor;
    use zams_cli::fst::{
        Kind::{Real, Wire},
        Writer,
    };

    let b = wire_and_eenet_pulse();
    b.recording(
        "dut.sp",
        "sar",
        "pulse",
        &[
            "--tick",
            "100fs",
            "--wave-grid",
            "uniform",
            "--fst-out",
            "live.fst",
        ],
    );

    // Only the event log sees the pulse. The sampled node voltages stay flat
    // even when the receiver and the Norton words change between rows.
    let mut wave = b.wave("pulse.xwf2");
    assert_eq!(column(&mut wave, "time_s"), [0., 4e-12]);
    assert_eq!(column(&mut wave, "d(pad__out)"), [3., 3.]);
    assert_eq!(column(&mut wave, "r(bias)"), [0., 0.]);
    let vars = [
        ("v(0)", Real),
        ("v(b)", Real),
        ("v(p)", Real),
        ("v(vdd)", Real),
        ("d(pad__out)", Wire),
        ("d(pad__oe)", Wire),
        ("d(pad)", Wire),
        ("r(bias)", Real),
        ("r(bias__g)", Real),
        ("r(bias__j)", Real),
    ];
    let idle = [0., 0., 0., 1., 3., 0., 0., 0., 0., 0.];
    let active = [0., 0., 0., 1., 1., 1., 1., 1., 0.25, 0.5];
    let export = ["wave", "export", "pulse.xwf2", "--format", "fst"];
    for (out, events) in [
        ("merged.fst", &["--events", "pulse.events"][..]),
        ("samples.fst", &[]),
    ] {
        success(b.run(&[&export[..], &["--out", out], events].concat()));
        let mut expected = Cursor::new(Vec::new());
        let mut writer = Writer::new(&mut expected, &vars).unwrap();
        writer.row(0, &idle).unwrap();
        if !events.is_empty() {
            writer.row(1200, &active).unwrap();
            writer.row(2700, &idle).unwrap();
            assert_eq!(b.bytes("live.fst"), b.bytes(out));
        }
        writer.row(4000, &idle).unwrap();
        writer.finish().unwrap();
        assert_eq!(b.bytes(out), expected.into_inner(), "{out}");
    }
}

fn wire_and_eenet_pulse() -> Bench {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "pulse\nVdd vdd 0 1\nRpull p 0 1k\nRb b 0 4\n.tran 1p 4p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"sample_ps":4,"io_udn":[{"port":"bias","node":"b"}],
           "io":[{"port":"pad","node":"p","rhi":5,"tr_ps":0}]}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
import zams_ee_pkg::*;
module sar(inout EEnet bias, inout wire pad);
    reg en = 0;
    assign bias = ee_thv(en, 2.0, 4.0);
    assign pad = en ? 1'b1 : 1'bz;
    initial begin #1.2 en = 1; #1.5 en = 0; end
endmodule"#,
    );
    b
}

#[test]
fn chained_checkpoints_preserve_fst_pulse_between_xwf2_rows() {
    let b = wire_and_eenet_pulse();
    let run = |name: &str, extra: &[&str], cut_fs: Option<u64>| {
        let fst = format!("{name}.fst");
        let flags = [
            "--tick",
            "100fs",
            "--wave-grid",
            "uniform",
            "--fst-out",
            &fst,
        ];
        let out = b.recording_output("dut.sp", "sar", name, &[&flags[..], extra].concat());
        if let Some(fs) = cut_fs {
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                err.contains(&format!("saved cosim checkpoint at {fs} fs")),
                "{name}: {err}"
            );
        }
        success(out);
    };
    run("cold", &[], None);
    // The pulse rises at 1200 fs and falls at 2700 fs. Neither edge is
    // sampled, so the second checkpoint must carry both events in its prefix.
    run("rise", &["--save-at", "1", "rise.ckpt"], Some(1200));
    run("direct", &["--save-at", "2", "direct.ckpt"], Some(2700));
    run(
        "chained",
        &["--restore", "rise.ckpt", "--save-at", "2", "chained.ckpt"],
        Some(2700),
    );
    run("restored", &["--restore", "chained.ckpt"], None);
    assert!(
        b.bytes("direct.ckpt") == b.bytes("chained.ckpt"),
        "checkpoint differs at falling edge"
    );
    assert_eq!(column(&mut b.wave("restored.xwf2"), "time_s"), [0., 4e-12]);
    for ext in ["xwf2", "events", "fst"] {
        let cold = b.bytes(&format!("cold.{ext}"));
        for name in ["rise", "direct", "chained", "restored"] {
            assert!(
                b.bytes(&format!("{name}.{ext}")) == cold,
                "{name}.{ext} differs from cold"
            );
        }
    }
    let export = ["wave", "export", "restored.xwf2", "--format", "fst"];
    success(b.run(&[&export[..], &["--out", "samples.fst"]].concat()));
    let merged = ["--events", "restored.events", "--out", "merged.fst"];
    success(b.run(&[&export[..], &merged].concat()));
    assert_ne!(b.bytes("samples.fst"), b.bytes("merged.fst"));
    assert_eq!(b.bytes("merged.fst"), b.bytes("cold.fst"));
}

#[test]
fn combinational_drive_uses_this_ticks_senses_including_at_startup() {
    let b = Bench::new();
    inverter(&b);
    let stdout = success(b.cosim("inverter.cir", &["--wave-grid", "uniform"]));
    assert!(stdout.lines().any(|s| s == "DUT startup"));
    let mut wave = b.wave("cosim.xwf2");
    assert_eq!(column(&mut wave, "d(cmp)"), [0., 0., 1., 1.]);
    assert_eq!(column(&mut wave, "d(drv)"), [1., 1., 0., 0.]);
    assert_eq!(
        wave.labels().iter().filter(|s| s.starts_with("v(")).count(),
        4
    );
    assert!(column(&mut wave, "v(pad)")[0] > 0.9);
}

fn check_nba_drive_at_sense_tick(stages: &str) {
    let b = Bench::new();
    inverter(&b);
    b.put(
        "dut.sv",
        &format!(
            "`timescale 1ps/1fs
module sar(input cmp,rail,zero, output logic drv = 0);
    {stages}
endmodule"
        ),
    );
    success(b.cosim("inverter.cir", &["--wave-grid", "uniform"]));
    let mut wave = b.wave("cosim.xwf2");
    assert_eq!(column(&mut wave, "d(cmp)"), [0., 0., 1., 1.]);
    assert_eq!(column(&mut wave, "d(drv)"), [0., 0., 1., 1.]);
}

#[test]
fn divided_clock_nba_reaches_the_drive_at_the_sense_tick() {
    check_nba_drive_at_sense_tick(
        "logic divided = 0;
         always_ff @(posedge cmp) divided <= ~divided;
         always_ff @(posedge divided) drv <= 1;",
    );
}

#[test]
fn three_stage_nba_reaches_the_drive_at_the_sense_tick() {
    check_nba_drive_at_sense_tick(
        "logic a = 0, b = 0;
         always_ff @(posedge cmp) a <= 1;
         always_ff @(posedge a) b <= 1;
         always_ff @(posedge b) drv <= 1;",
    );
}

#[test]
fn oscillating_nba_drive_fails_before_publishing() {
    let b = Bench::new();
    inverter(&b);
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input cmp,rail,zero, output logic drv = 0);
    integer changes = 0;
    always @(posedge cmp or drv) if (cmp && changes < 128) begin
        changes = changes + 1;
        drv <= ~drv;
    end
endmodule",
    );
    let out = b.cosim("inverter.cir", &[]);
    assert!(!out.status.success());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("drives did not settle at 2 ps"),
        "{out:?}"
    );
    assert!(!b.0.join("cosim.xwf2").exists());
    assert!(!b.0.join("cosim.events").exists());
}

#[test]
fn icarus_preserves_runtime_memory_on_either_output_path() {
    let b = Bench::new();
    inverter(&b);
    b.put(
        "dut.sv",
        r#"module sar(input cmp,rail,zero, output drv);
    reg mem [0:0];
    initial $readmemh("rom.hex", mem);
    assign drv = mem[0];
endmodule"#,
    );
    b.put("rom.hex", "1\n");
    for flag in ["--wave-out", "--event-log"] {
        let out = b.cosim("inverter.cir", &["--sv-backend", "icarus", flag, "rom.hex"]);
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("conflicting"));
        assert_eq!(b.bytes("rom.hex"), b"1\n");
        assert!(!b.0.join("cosim.xwf2").exists());
        assert!(!b.0.join("cosim.events").exists());
    }
}

#[test]
fn cosim_resolves_source_relative_and_explicit_sv_includes() {
    let b = Bench::new();
    inverter(&b);
    for dir in ["rtl", "shared headers", "common"] {
        fs::create_dir(b.0.join(dir)).unwrap();
    }
    b.put("rtl/top.sv", "`include \"defs.svh\"\n");
    b.put(
        "defs.svh",
        "// A same-named file in the caller's directory must not shadow rtl/defs.svh.\n",
    );
    fs::copy(b.0.join("dut.sv"), b.0.join("rtl/defs.svh")).unwrap();
    let args = [
        "cosim",
        "--netlist",
        "inverter.cir",
        "--sv",
        "rtl/top.sv",
        "--top",
        "sar",
        "--connect",
        "map.json",
    ];
    success(b.run(&[&args[..], &["--wave-grid", "uniform"]].concat()));
    assert_eq!(
        column(&mut b.wave("cosim.xwf2"), "d(drv)"),
        [1., 1., 0., 0.]
    );

    b.put("rtl/defs.svh", "`include \"ports.svh\"\n");
    b.put("shared headers/ports.svh", "`include \"body.svh\"\n");
    fs::copy(b.0.join("dut.sv"), b.0.join("common/body.svh")).unwrap();
    let sweep = |extra: &[&str]| {
        let output =
            success(b.run(&[&args[..], &["--sweep", "--probe", "d(drv)"], extra].concat()));
        assert!(
            output.lines().nth(1).unwrap().starts_with("0,0,"),
            "{output}"
        );
    };
    sweep(&["--sv-include", "shared headers", "--sv-include", "common"]);
    if let Some(bin) = xezim::binary() {
        sweep(&[
            "-I",
            "shared headers",
            "--include-dir",
            "common",
            "--sv-backend",
            "xezim",
            "--sv-bin",
            bin.to_str().unwrap(),
        ]);
    }
}

#[test]
fn included_headers_survive_either_output_path() {
    let b = Bench::new();
    inverter(&b);
    let dut = b.bytes("dut.sv");
    b.put("dut.sv", "`include \"outer.svh\"");
    b.put("outer.svh", "`include \"inner.svh\"");
    fs::write(b.0.join("inner.svh"), &dut).unwrap();
    for flag in ["--event-log", "--wave", "--wave-out", "--vcd-out"] {
        let out = b.cosim("inverter.cir", &[flag, "inner.svh"]);
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("conflicting"));
        assert_eq!(b.bytes("inner.svh"), dut);
        assert!(!b.0.join("cosim.events").exists());
        assert!(!b.0.join("cosim.xwf2").exists());
    }
}

#[cfg(unix)]
#[test]
fn stop_acknowledgement_closes_stdin_before_draining_stdout_and_publishing_events() {
    use std::os::unix::fs::PermissionsExt;
    let b = Bench::new();
    inverter(&b);
    // A bounded read makes an EOF regression fail without hanging the suite.
    b.put(
        "backend",
        r#"#!/bin/bash
set -eu
for tick in 0 1 2 3; do
    echo "ZAMS_COSIM $tick"
    read -r senses
    echo "ZAMS_COSIM $tick 0"
    read -r ack
    test "$ack" = 0
done
status=0
read -r -t 3 extra || status=$?
test "$status" = 1
echo 'received EOF'
if test -f fail-wave; then mkdir cosim.xwf2; fi
"#,
    );
    fs::set_permissions(b.0.join("backend"), fs::Permissions::from_mode(0o700)).unwrap();
    let run = || {
        b.cosim(
            "inverter.cir",
            &[
                "--mode",
                "sampled",
                "--sv-backend",
                "cmd",
                "--sv-bin",
                "./backend",
            ],
        )
    };
    let stdout = success(run());
    assert!(stdout.contains("received EOF"));
    assert!(stdout.lines().any(|line| line == "ipc_exchanges=4"));
    fs::remove_file(b.0.join("cosim.xwf2")).unwrap();
    fs::remove_file(b.0.join("cosim.events")).unwrap();
    b.put("fail-wave", "");
    let out = run();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stdout).contains("received EOF"));
    assert!(!b.0.join("cosim.events").exists());
}

#[test]
fn deck_options_reach_loader_and_supply_aliases_cannot_be_driven() {
    let b = Bench::new();
    inverter(&b);
    for (key, value, diagnostic) in [
        ("--variation", "all", "requires a Spectre statistics block"),
        ("--param-seed", "bad", "invalid digit"),
        ("--osdi", "absent.osdi", "absent.osdi"),
        ("--parasitics", "absent.dspf", "absent.dspf"),
    ] {
        let out = b.cosim("inverter.cir", &[key, value]);
        assert!(!out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(diagnostic),
            "{out:?}"
        );
    }
    for pad in ["GND", "Vdd", "input"] {
        b.put(
            "map.json",
            &format!(r#"{{"vss":"input","d2a":[{{"port":"drv","node":"{pad}"}}]}}"#),
        );
        let out = b.cosim("inverter.cir", &[]);
        assert!(!out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("cannot drive"),
            "{out:?}"
        );
    }
}

#[test]
fn nonblocking_drives_settle_at_startup_and_each_posedge_including_stop() {
    let b = Bench::new();
    inverter(&b);
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input cmp,rail,zero, output pad);
    bit clk;
    always #1 clk = ~clk;
    logic drv;
    initial drv <= 1'b0;
    always_ff @(posedge clk) drv <= ~drv;
    assign pad = drv;
endmodule",
    );
    b.put("map.json", r#"{"d2a":[{"port":"pad","node":"pad"}]}"#);
    success(b.cosim("inverter.cir", &["--wave-grid", "uniform"]));
    let mut w = b.wave("cosim.xwf2");
    assert_eq!(column(&mut w, "d(pad)"), [0., 1., 1., 0.]);
    let voltages = column(&mut w, "v(pad)");
    assert!(voltages[0].abs() < 1e-9 && voltages[3].abs() < 1e-9);
    assert!(voltages[1] > 0.9 && voltages[2] > 0.9);
    assert_eq!(String::from_utf8(b.bytes("cosim.events")).unwrap(), "0.0000000000000000\td2a\tpad\t0\n1.0000000000000000\td2a\tpad\t1\n3.0000000000000000\td2a\tpad\t0\n");
}

#[cfg(unix)]
#[test]
fn opaque_backends_preserve_include_files_and_icarus_preserves_its_compiler() {
    use std::os::unix::fs::PermissionsExt;
    let b = Bench::new();
    inverter(&b);
    let source = b.bytes("dut.sv");
    fs::write(b.0.join("logic.inc"), &source).unwrap();
    b.put("dut.sv", "`include \"logic.inc\"");
    for backend in ["cmd", "xezim"] {
        for flag in ["--wave", "--event-log"] {
            let out = b.cosim(
                "inverter.cir",
                &[
                    "--sv-bin",
                    "/bin/false",
                    "--sv-backend",
                    backend,
                    flag,
                    "logic.inc",
                ],
            );
            assert!(!out.status.success());
            assert!(String::from_utf8_lossy(&out.stderr).contains("conflicting"));
            assert_eq!(b.bytes("logic.inc"), source);
        }
    }
    let wrapper = "#!/bin/sh\nexec iverilog \"$@\"\n";
    b.put("compiler", wrapper);
    fs::set_permissions(b.0.join("compiler"), fs::Permissions::from_mode(0o700)).unwrap();
    std::os::unix::fs::symlink("compiler", b.0.join("alias")).unwrap();
    // The OS skips the first PATH candidate when its interpreter is absent.
    // The compiler actually invoked through the bare name must remain protected.
    let early = b.0.join("early");
    fs::create_dir(&early).unwrap();
    b.put("early/compiler", "#!/nonexistent/zams-interpreter\n");
    fs::set_permissions(early.join("compiler"), fs::Permissions::from_mode(0o700)).unwrap();
    let search = std::env::join_paths(
        [early, b.0.clone()]
            .into_iter()
            .chain(std::env::split_paths(&std::env::var_os("PATH").unwrap())),
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&b.0)
        .env("PATH", search)
        .args([
            "cosim",
            "--netlist",
            "inverter.cir",
            "--connect",
            "map.json",
            "--sv",
            "dut.sv",
            "--top",
            "sar",
            "--sv-backend",
            "icarus",
            "--sv-bin",
            "compiler",
            "--wave",
            "alias",
        ])
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("conflicting"),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(b.bytes("compiler"), wrapper.as_bytes());
    for flag in ["--wave", "--event-log"] {
        let out = b.cosim("inverter.cir", &["--sv-bin", "./compiler", flag, "alias"]);
        assert!(!out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("conflicting"),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(b.bytes("compiler"), wrapper.as_bytes());
    }
}

#[test]
fn rejects_negative_behavioral_resistance_between_sv_samples() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(input wire sense); endmodule");
    b.put(
        "map.json",
        r#"{"sample_ps":10,"a2d":[{"port":"sense","node":"vdd"}]}"#,
    );
    b.put("corner.sp", "interior corner\nVdd vdd 0 1\nVctrl ctrl 0 PWL(0 1 4.49p 1 4.5p -1 8p 1)\nRbad vdd 0 r='1k*v(ctrl)'\n.tran 1p 20p");
    let out = b.cosim("corner.sp", &[]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success()
            && err.contains("rbad: behavioral resistance must be finite and positive")
            && err.contains("at t=4.5e-12"),
        "{err}"
    );
}

#[test]
fn early_drives_discard_bounded_work_as_stop_increases() {
    let b = Bench::new();
    b.put("map.json", r#"{"sample_ps":100,"a2d":[{"port":"ready","node":"vdd"}],"d2a":[{"port":"d","node":"pad"}]}"#);
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input ready, output reg d = 0);
    initial repeat (8) #10 d <= ~d;
endmodule",
    );
    let mut baseline = None;
    for stop in [1000, 5000] {
        b.put(
            "quiet.sp",
            &format!("quiet receiver\nVdd vdd 0 1\nRload pad 0 1k\n.tran 1p {stop}p"),
        );
        let stdout = success(b.cosim(
            "quiet.sp",
            &[
                "--wave",
                &format!("{stop}.xwf2"),
                "--event-log",
                &format!("{stop}.events"),
            ],
        ));
        let metric = |key| {
            stdout
                .lines()
                .find_map(|s| s.strip_prefix(key))
                .unwrap()
                .parse::<u64>()
                .unwrap()
        };
        let rollbacks = metric("rollback_count=");
        let wasted = metric("wasted_steps=");
        assert!(
            (1..=8).contains(&rollbacks) && wasted <= rollbacks * 257,
            "{stdout}"
        );
        assert_eq!(*baseline.get_or_insert(wasted), wasted);
    }
}

#[test]
fn speculative_failure_yields_to_an_earlier_drive() {
    let b = Bench::new();
    b.put("future.sp", "future invalid load\nVdd vdd 0 1\nRload pad 0 1k\nBload pad 0 I=if(time>=8p&&v(pad)<0.5,sqrt(-1),0)\n.tran 1p 16p");
    b.put(
        "map.json",
        r#"{"d2a":[{"port":"d","node":"pad"}],"a2d":[{"port":"ready","node":"vdd"}]}"#,
    );
    let dut = "`timescale 1ps/1fs
module sar(input ready, output reg d = 0);
    initial #4 d <= 1;
endmodule";
    b.put("dut.sv", dut);
    for mode in ["sampled", "event"] {
        let wave = format!("{mode}.xwf2");
        let log = format!("{mode}.events");
        let stdout = success(b.cosim(
            "future.sp",
            &[
                "--mode",
                mode,
                "--wave-grid",
                "uniform",
                "--wave",
                &wave,
                "--event-log",
                &log,
            ],
        ));
        if mode == "event" {
            // Startup, the drive at 4 ps that interrupts the safe prefix, and stop.
            assert!(stdout.lines().any(|s| s == "ipc_exchanges=3"), "{stdout}");
        }
    }
    assert_eq!(b.bytes("sampled.xwf2"), b.bytes("event.xwf2"));
    assert_eq!(b.bytes("sampled.events"), b.bytes("event.events"));

    // Without the correcting drive, the committed advance must still fail.
    b.put("dut.sv", &dut.replace("#4 d <= 1", "#4 d <= 0"));
    let out = b.cosim("future.sp", &[]);
    assert!(!out.status.success());
    assert!(!b.0.join("cosim.xwf2").exists());
}

#[test]
fn ten_ps_nba_clock_captures_new_sense_at_event_deadline() {
    let b = Bench::new();
    // The analog threshold and internal NBA clock coincide at 10 ps.
    b.put(
        "ramp.sp",
        "ramp\nVdd vdd 0 1\nVin in 0 PWL(0 0 10p 0.5 20p 1)\nRload pad 0 1k\n.tran 1p 20p",
    );
    b.put("map.json", r#"{"high_ratio":0.5,"a2d":[{"port":"sense","node":"in"}],"d2a":[{"port":"q","node":"pad"}]}"#);
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input sense, output reg q = 0);
    reg clk = 0;
    initial #10 clk <= 1;
    always @(posedge clk) q <= sense;
endmodule",
    );
    let mut baseline = None;
    for mode in ["sampled", "event"] {
        let wave = format!("{mode}.xwf2");
        let log = format!("{mode}.events");
        success(b.cosim(
            "ramp.sp",
            &[
                "--mode",
                mode,
                "--wave-grid",
                "uniform",
                "--wave",
                &wave,
                "--event-log",
                &log,
            ],
        ));
        let q = column(&mut b.wave(&wave), "d(q)");
        assert_eq!(&q[9..=10], &[0., 1.], "{mode}");
        let trace = (b.bytes(&wave), b.bytes(&log));
        assert_eq!(baseline.get_or_insert_with(|| trace.clone()), &trace);
    }
}

#[test]
fn interrupted_rc_prediction_matches_analytic_crossings_and_sampled_replay() {
    let b = Bench::new();
    b.put(
        "rc.sp",
        "RC step response\nVdd vdd 0 1\nR1 pad out 950\nC1 out 0 10f\n.tran 0.05p 50p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"d2a":[{"port":"drive","node":"pad"}],"a2d":[{"port":"sense","node":"out"}]}"#,
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input sense, output reg drive);
    initial begin drive <= 1; #4 drive <= 0; #16 drive <= 1; #17 drive <= 0; end
    always @(sense) $display(\"SENSE %0d %b\", $time, sense);
endmodule",
    );
    // Both rail paths have R = 950 + 50 ohms, so tau = 10 ps. The
    // interrupted first charge never reaches the rising threshold.
    let tau = 10_f64;
    let v20 = (1. - (-4. / tau).exp()) * (-16. / tau).exp();
    let rise = 20. + tau * (3. * (1. - v20)).ln();
    let v37 = 1. - (1. - v20) * (-17. / tau).exp();
    let fall = 37. + tau * (3. * v37).ln();
    let mut baseline = None;
    for (mode, threads) in [("sampled", "1"), ("event", "1"), ("event", "20")] {
        let name = format!("{mode}-{threads}");
        let wave = format!("{name}.xwf2");
        let log = format!("{name}.events");
        let stdout = success(b.cosim(
            "rc.sp",
            &[
                "--mode",
                mode,
                "--wave-grid",
                "uniform",
                "--threads",
                threads,
                "--wave",
                &wave,
                "--event-log",
                &log,
            ],
        ));
        let recorded = b.bytes(&log);
        let crossings = edges(&recorded, "sense");
        assert_eq!(crossings.len(), 2);
        for ((actual, bit), (analytic, expected_bit)) in
            crossings.into_iter().zip([(rise, 1), (fall, 0)])
        {
            assert_eq!(bit, expected_bit);
            assert!(
                (actual - analytic).abs() < 0.01,
                "{actual} vs {analytic} ps"
            );
            assert!(stdout
                .lines()
                .any(|l| l == format!("SENSE {} {bit}", analytic.ceil())));
        }
        let trace = (b.bytes(&wave), recorded);
        assert_eq!(
            baseline.get_or_insert_with(|| trace.clone()),
            &trace,
            "{name}"
        );
    }
}

#[cfg(unix)]
#[test]
fn event_ack_delivers_jump_then_reserves_stop_and_closes_the_pipe() {
    use std::os::unix::fs::PermissionsExt;
    let b = Bench::new();
    b.put(
        "pad.sp",
        "direct feedback\nVdd vdd 0 1\nRload pad 0 1k\n.tran 1p 100p\n.end",
    );
    b.put("dut.sv", "module sar(output d, input s); endmodule");
    b.put(
        "map.json",
        r#"{"d2a":[{"port":"d","node":"pad"}],"a2d":[{"port":"s","node":"pad"}]}"#,
    );
    b.put(
        "peer",
        r#"#!/bin/bash
set -eu
exchange() {
    echo "ZAMS_COSIM $1"
    read -r -t 5 sense
    test "$sense" = "$2"
    echo "ZAMS_COSIM $1 $3"
    read -r -t 5 deadline
    test "$deadline" = "$4"
}
exchange 0 0 1 1
exchange 1 1 1 100
exchange 70 1 0 71
exchange 71 0 0 100
exchange 100 0 0 100
rc=0
read -r -t 5 extra || rc=$?
test "$rc" = 1
"#,
    );
    fs::set_permissions(b.0.join("peer"), fs::Permissions::from_mode(0o700)).unwrap();
    let stdout = success(b.cosim(
        "pad.sp",
        &[
            "--wave-grid",
            "uniform",
            "--sv-backend",
            "cmd",
            "--sv-bin",
            "./peer",
        ],
    ));
    assert!(stdout.lines().any(|line| line == "ipc_exchanges=5"));
    let mut w = b.wave("cosim.xwf2");
    assert_eq!(w.rows(), 101);
    let dv = column(&mut w, "d(d)");
    assert!(dv[..70].iter().all(|&v| v == 1.));
    assert!(dv[70..].iter().all(|&v| v == 0.));
}

#[path = "cosim/psp103.rs"]
mod psp103;

fn profile_ms(profile: &str) -> f64 {
    [
        "compile_prep_ms",
        "sv_wait_io_ms",
        "analog_open_ms",
        "analog_settle_ms",
        "analog_reserve_ms",
        "grid_seal_record_ms",
    ]
    .iter()
    .map(|key| {
        let prefix = format!("{key}=");
        let ms: f64 = profile
            .lines()
            .find_map(|l| l.strip_prefix(&prefix))
            .unwrap()
            .parse()
            .unwrap();
        assert!(ms > 0., "{key}={ms}");
        ms
    })
    .sum()
}

#[path = "cosim/pmic.rs"]
mod pmic;

#[test]
fn mode_selects_the_recording_grid() {
    let b = Bench::new();
    inverter(&b);
    b.put(
        "map.json",
        &String::from_utf8(b.bytes("map.json"))
            .unwrap()
            .replacen('{', r#"{"sample_ps":2,"#, 1),
    );
    for (mode, expected) in [("event", "adaptive"), ("sampled", "uniform")] {
        for grid in ["default", expected] {
            let wave = format!("{mode}-{grid}.xwf2");
            let log = format!("{mode}-{grid}.events");
            let mut flags = vec!["--mode", mode, "--wave", &wave, "--event-log", &log];
            if grid != "default" {
                flags.extend(["--wave-grid", grid]);
            }
            success(b.cosim("inverter.cir", &flags));
        }
        for ext in ["events", "xwf2"] {
            assert_eq!(
                b.bytes(&format!("{mode}-default.{ext}")),
                b.bytes(&format!("{mode}-{expected}.{ext}"))
            );
        }
    }
    assert_eq!(
        column(&mut b.wave("sampled-default.xwf2"), "time_s"),
        [0., 2e-12, 3e-12]
    );
    assert!(b.wave("event-default.xwf2").rows() > 3);
}

#[test]
fn uniform_preflight_counts_the_terminal_partial_period_before_launch() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(input sense); endmodule");
    b.put(
        "map.json",
        r#"{"sample_ps":2,"a2d":[{"port":"sense","node":"missing"}]}"#,
    );
    for (stop, diagnostic) in [
        ("19999998p", "unknown analog node"),
        ("19999999p", "10000001 rows"),
    ] {
        b.put(
            "long.sp",
            &format!("long run\nVdd vdd 0 1\n.tran 1n {stop}\n.end"),
        );
        for mode in ["event", "sampled"] {
            let out = b.cosim("long.sp", &["--mode", mode, "--wave-grid", "uniform"]);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(!out.status.success() && err.contains(diagnostic), "{err}");
            if stop == "19999999p" {
                assert!(
                    err.contains("--wave-grid adaptive") && err.contains("sample_ps to at least 3"),
                    "{err}"
                );
            }
        }
    }
    assert!(!b.0.join("cosim.xwf2").exists() && !b.0.join("cosim.events").exists());
}

#[test]
fn uniform_profile_probes_and_offline_vcd_share_one_recording() {
    let b = Bench::new();
    b.put("dut.sv", include_str!("cosim/sar.sv"));
    b.put("dut.sp", include_str!("cosim/sar.cir"));
    let map = include_str!("cosim/map.json");
    b.put("map.json", map);
    let normal = success(b.cosim("dut.sp", &["--wave-grid", "uniform"]));
    assert!(!normal.contains("compile_prep_ms"));
    let start = std::time::Instant::now();
    let profile = success(b.cosim(
        "dut.sp",
        &[
            "--wave-grid",
            "uniform",
            "--profile",
            "--wave",
            "profile.wave",
            "--event-log",
            "profile.events",
            "--vcd-out",
            "profile.vcd",
        ],
    ));
    let elapsed = start.elapsed().as_secs_f64() * 1000.;
    let total = profile_ms(&profile);
    assert!(
        total <= elapsed,
        "buckets sum to {total} ms in {elapsed} ms"
    );
    assert_eq!(b.bytes("cosim.xwf2"), b.bytes("profile.wave"));
    assert_eq!(b.bytes("cosim.events"), b.bytes("profile.events"));

    b.put(
        "map.json",
        &map.replacen('{', r#"{"probes":["err","in","VDD","ERR"],"#, 1),
    );
    success(b.cosim(
        "dut.sp",
        &[
            "--wave-grid",
            "uniform",
            "--wave",
            "probe.wave",
            "--event-log",
            "probe.events",
            "--vcd-out",
            "probe.vcd",
        ],
    ));
    assert_eq!(b.bytes("cosim.events"), b.bytes("probe.events"));
    let mut wave = b.wave("probe.wave");
    assert!(column(&mut wave, "v(in)")
        .iter()
        .all(|v| (*v - 0.68).abs() < 1e-10));
    assert!(column(&mut wave, "v(err)").windows(2).any(|w| w[0] != w[1]));
    assert_eq!(wave.labels().len(), b.wave("cosim.xwf2").labels().len() + 2);
    let offline = b.run(&[
        "wave",
        "export",
        "probe.wave",
        "--format",
        "vcd",
        "--events",
        "probe.events",
    ]);
    assert!(offline.status.success(), "{offline:?}");
    assert_eq!(offline.stdout, b.bytes("probe.vcd"));

    b.put(
        "map.json",
        &map.replacen('{', r#"{"probes":["missing"],"#, 1),
    );
    let out = b.cosim("dut.sp", &[]);
    assert!(String::from_utf8_lossy(&out.stderr).contains("unknown analog node"));
}

#[test]
fn pulse_failure_leaves_all_cosim_destinations_unpublished() {
    let b = Bench::new();
    b.put("dut.sv", "`timescale 1ps/1fs\nmodule sar(output reg q=0); initial begin #1 q=1; #1 q=0; end endmodule");
    b.put("map.json", r#"{"d2a":[{"port":"q","node":"pad"}]}"#);
    b.put(
        "dut.sp",
        "pulse\nVdd vdd 0 1\nRpad pad 0 1k\n.tran 1p 4p\n.end",
    );
    for trace_args in [
        vec![],
        vec!["--vcd-out", "failed.vcd"],
        vec!["--fst-out", "failed.fst"],
    ] {
        let mut args = vec!["--min-pulse-ps", "1.0000000000000000000001"];
        args.extend(trace_args);
        let out = b.cosim("dut.sp", &args);
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("d(q) high pulse"));
        for file in ["cosim.xwf2", "cosim.events", "failed.vcd", "failed.fst"] {
            assert!(!b.0.join(file).exists());
        }
    }
    success(b.cosim("dut.sp", &["--min-pulse-ps", "1"]));
}

#[cfg(unix)]
#[path = "cosim/split.rs"]
mod split;

#[path = "cosim/domains.rs"]
mod domains;

#[test]
fn icarus_native_real_acmi_closed_loop() {
    let b = Bench::new();
    b.put("dut.sv", include_str!("cosim/real_feedback.sv"));
    b.put(
        "loop.sp",
        "Real feedback\nRload pad 0 10\n.tran 1p 11p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"acmi":[{"port":"drive","node":"pad","r_ohm":10},{"port":"sense","node":"pad"}]}"#,
    );

    for mode in ["event", "sampled"] {
        b.recording(
            "loop.sp",
            "controller",
            mode,
            &[
                "--sv-backend",
                "icarus",
                "--sv-bin",
                "iverilog",
                "--mode",
                mode,
                "--wave-grid",
                "uniform",
            ],
        );
        let mut wave = b.wave(&format!("{mode}.xwf2"));
        let drive = column(&mut wave, "r(drive)");
        let pad = column(&mut wave, "v(pad)");
        let sense = column(&mut wave, "r(sense)");

        // Equal source and load resistances halve the drive. Each new drive
        // subtracts the previous pad voltage from 1.5 V.
        let mut expected = 1.5;
        for tick in [0, 3, 6, 9] {
            assert!((drive[tick] - expected).abs() < 1e-9, "{mode}: {drive:?}");
            let settled = tick + 2;
            let voltage = expected / 2.0;
            assert!((pad[settled] - voltage).abs() < 1e-9, "{mode}: {pad:?}");
            assert!((sense[settled] - voltage).abs() < 1e-9, "{mode}: {sense:?}");
            expected = 1.5 - voltage;
        }
    }
}

#[path = "cosim/acmi.rs"]
mod acmi;

#[path = "cosim/sv_top.rs"]
mod sv_top;

#[path = "cosim/real_ports.rs"]
mod real_ports;

#[path = "cosim/rnm.rs"]
mod rnm;

#[path = "cosim/udn.rs"]
mod udn;

#[path = "cosim/portable.rs"]
mod portable;

#[path = "cosim/floating.rs"]
mod floating;

#[cfg(unix)]
#[path = "cosim/sweep.rs"]
mod sweep;

#[cfg(unix)]
#[path = "cosim/checkpoint.rs"]
mod checkpoint;

#[path = "cosim/ie_report.rs"]
mod ie_report;

#[path = "../../zams-solve/tests/support/json.rs"]
#[allow(dead_code)]
mod json;

#[cfg(unix)]
#[path = "cosim/spice_top.rs"]
mod spice_top;

#[cfg(unix)]
#[path = "cosim/open_pdk.rs"]
mod open_pdk;

#[test]
fn solver_overrides_match_deck_settings_and_preserve_default_tran() {
    let b = Bench::new();
    b.put(
        "map.json",
        r#"{"sample_ps":1000,"a2d":[{"port":"sense","node":"out"}]}"#,
    );
    b.put("dut.sv", "module sar(input sense); endmodule");
    let run = |name: &str, tran: &str, preset: &str, flags: &[&str]| {
        b.put("rc.sp", &format!("RC ramp\nVdd vdd 0 1\nVr in 0 PWL(0 0 10n 1 30n 0)\nR1 in out 100\nC1 out 0 100p\n.option method=trbdf2 errpreset={preset}\n.tran {tran}\n.end"));
        let wave = format!("{name}.xwf2");
        let events = format!("{name}.events");
        let mut args = vec!["--wave", &wave, "--event-log", &events];
        args.extend_from_slice(flags);
        let stdout = success(b.cosim("rc.sp", &args));
        stdout
            .lines()
            .find(|s| s.starts_with("committed_trajectory_hash="))
            .unwrap()
            .to_owned()
    };
    let default = run("two", "1n 100n", "moderate", &[]);
    assert_eq!(default, run("four", "1n 100n 0 1n", "moderate", &[]));
    let step = run("step", "1n 100n", "moderate", &["--max-step", "5e-9"]);
    assert_ne!(default, step);
    assert_eq!(step, run("deck_step", "1n 100n 0 5n", "moderate", &[]));
    let both = run(
        "both",
        "1n 100n",
        "moderate",
        &["--max-step", "5ns", "--errpreset", "liberal"],
    );
    assert_ne!(step, both);
    assert_eq!(both, run("deck_both", "1n 100n 0 5n", "liberal", &[]));
    for (flag, value) in [
        ("--max-step", "0"),
        ("--max-step", "-2"),
        ("--max-step", "NaN"),
        ("--max-step", "1fortnight"),
        ("--errpreset", "bad"),
    ] {
        let out = b.cosim("rc.sp", &[flag, value]);
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains(flag.trim_start_matches('-')));
    }
}

fn long_mixed_timescale(backend: &str, exe: &str) {
    let b = Bench::new();
    b.put(
        "quiet.sp",
        "Quiet pad\nVdd vdd 0 1\nRpad pad 0 1k\n.tran 1 21000000000004p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"sample_ps":21000000000001,"d2a":[{"port":"drive","node":"pad"}]}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ns/1ps
module sar(output drive);
    reg arm=0;
    initial begin
        repeat (42) #500000000;
        arm=1;
    end
    fine pulse(arm,drive);
endmodule
`timescale 1fs/1fs
module fine(input arm, output reg drive=0);
    always @(posedge arm) begin
        #1 drive <= 1;
        if ($time != 64'd21000000000000001) $fatal(1, "lost first fs");
        // Occurs in the ACK window of the first event-mode exchange after 21 s.
        #1000 drive <= 0;
        if ($time != 64'd21000000000001001) $fatal(1, "lost ACK-window edge");
    end
    final if ($time != 64'd21000000000004001) $fatal(1, "incorrect final ACK time");
endmodule"#,
    );
    for (mode, fall, count) in [("event", 2, 4), ("sampled", 4, 3)] {
        let wave = format!("{mode}.xwf2");
        let log = format!("{mode}.events");
        let stdout = success(b.cosim(
            "quiet.sp",
            &[
                "--mode",
                mode,
                "--sv-backend",
                backend,
                "--sv-bin",
                exe,
                "--wave-out",
                &wave,
                "--event-log",
                &log,
            ],
        ));
        assert!(
            stdout.contains(&format!("ipc_exchanges={count}\n")),
            "{stdout}"
        );
        assert_eq!(
            String::from_utf8(b.bytes(&log)).unwrap(),
            format!(
                "0.0000000000000000\td2a\tdrive\t0\n\
             21000000000001.0000000000000000\td2a\tdrive\t1\n\
             2100000000000{fall}.0000000000000000\td2a\tdrive\t0\n"
            )
        );
    }
}

#[test]
fn long_mixed_timescale_icarus() {
    long_mixed_timescale("icarus", "iverilog");
}

#[test]
fn long_mixed_timescale_xezim() {
    if let Some(exe) = xezim::binary() {
        long_mixed_timescale("xezim", exe.to_str().unwrap());
    }
}

#[path = "cosim/subps.rs"]
mod subps;

#[test]
fn only_unit_dependent_delays_require_a_dut_timebase() {
    let b = Bench::new();
    b.put(
        "pad.sp",
        "Timing preflight\nVdd vdd 0 1\nRpad pad 0 1k\n.tran 1p 4p\n.end",
    );
    b.put("map.json", r#"{"d2a":[{"port":"q","node":"pad"}]}"#);
    let mut peers = vec![("icarus", "iverilog".into())];
    peers.extend(xezim::binary().map(|p| ("xezim", p)));
    for (backend, bin) in peers {
        for (i, (source, reject)) in [
            ("module sar(output reg q=0); initial #1.5 q=1; endmodule", true),
            ("`timescale 1ps/1ps\nmodule child; endmodule\n`resetall\nmodule sar(output reg q=0); initial #(2) q=1; endmodule", true),
            ("module sar #(parameter N=2)(output q); child #(N) a(q); endmodule\nmodule child #(parameter N=1)(output reg q=0); initial begin #0 q=1; $display(\"#9\"); end endmodule // #7", false),
            ("module sar(output reg q=0); timeunit 1ps; timeprecision 1fs; initial #2 q=1; endmodule", false),
            ("`include \"scaled.svh\"\nmodule sar(output reg q=0); initial #`DELAY q=1; endmodule", false),
            ("`include \"scaled.svh\"\n`resetall\nmodule sar(output reg q=0); initial #`DELAY q=1; endmodule", true),
        ].into_iter().enumerate() {
            b.put("scaled.svh", "`timescale 1ps/1fs\n`define DELAY 2\n");
            b.put("dut.sv",source);
            let wave = format!("{backend}{i}.xwf2");
            let out = b.cosim("pad.sp",&["--sv-backend",backend,"--sv-bin",bin.to_str().unwrap(),"--wave",&wave,"--event-log",&format!("{backend}{i}.events")]);
            if reject {
                assert!(!out.status.success() && String::from_utf8_lossy(&out.stderr).contains("COSIM-UNTIMED-DELAY"), "{backend} {i}: {out:?}");
                assert!(!b.0.join(wave).exists());
            } else { success(out); }
        }
    }
}

#[cfg(unix)]
#[path = "cosim/trannoise.rs"]
mod trannoise;

#[path = "cosim/islands.rs"]
mod islands;

#[test]
fn dense_measurements_and_final_probes_survive_grid_changes_and_restore() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "scalar discontinuities
Vdd vdd 0 1
Rpad pad 0 1
Vtriangle hidden 0 PWL(0 0 3p 0 4p 3 5p 0)
.tran 1p 8p
.meas tran area integ v(pad)
.meas tran peak max v(hidden)
.meas tran incoming find v(pad) at=8p
.meas tran final_edge when v(pad)=0.5 rise=last
.meas tran slope deriv v(pad) at=8p
.meas tran edge_slope deriv v(pad) when v(pad)=0.5 rise=last
.end",
    );
    b.put(
        "map.json",
        r#"{"sample_ps":8,"a2d":[{"port":"rail","node":"vdd"}],
        "d2a_real":[{"port":"word","node":"pad","r_ohm":1}]}"#,
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input rail, output reg [63:0] word);
initial begin word=0; #2 word=$realtobits(2.0); #2 word=0; #4 word=$realtobits(2.0); end
endmodule",
    );
    for (tag, mode, grid, checkpoint) in [
        ("uniform", "event", "uniform", vec!["--save-at", "4", "cut"]),
        ("restore", "event", "uniform", vec!["--restore", "cut"]),
        ("adaptive", "event", "adaptive", vec![]),
        ("sampled", "sampled", "uniform", vec![]),
    ] {
        let wave = format!("{tag}.wave");
        let events = format!("{tag}.events");
        let mut args = vec![
            "--mode",
            mode,
            "--wave-grid",
            grid,
            "--wave",
            &wave,
            "--event-log",
            &events,
            "--probe",
            "r(word),v(pad),d(rail),v(hidden)",
        ];
        args.extend(checkpoint);
        let stdout = success(b.cosim("dut.sp", &args));
        let scalars: Vec<_> = stdout
            .lines()
            .filter_map(|line| line.split_once(" = "))
            .collect();
        let labels: Vec<_> = scalars.iter().map(|&(name, _)| name).collect();
        assert_eq!(
            labels,
            [
                "r(word)",
                "v(pad)",
                "d(rail)",
                "v(hidden)",
                "area",
                "peak",
                "incoming",
                "final_edge",
                "slope",
                "edge_slope"
            ]
        );
        let number = |i: usize| scalars[i].1.parse::<f64>().unwrap();
        assert_eq!(number(0), 2.);
        assert!((number(1) - 1.).abs() < 1e-9);
        assert_eq!((number(2), number(3)), (1., 0.));
        let expected = if mode == "event" { 2e-12 } else { 0. };
        assert!((number(4) - expected).abs() < 1e-21, "{tag}: {scalars:?}");
        assert_eq!((number(5), number(6), number(7)), (3., 0., 8e-12));
        assert!(scalars[8..].iter().all(|&(_, value)| value == "unresolved"));
        if grid == "uniform" {
            assert_eq!(b.wave(&wave).rows(), 2);
        }
    }
}

#[test]
fn measurements_start_at_settled_drive_and_use_decimal_tick_coordinates() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "drive measurements
Vdd vdd 0 1
Rrst rst 0 1k
Rout pad 0 1k
Vsin tone 0 SIN(0 1 1g)
.tran 1n 4n
.meas tran minimum min v(rst)
.meas tran initial find v(rst) at=0
.meas tran phantom when v(rst)=0.5 rise=1
.meas tran flat deriv v(rst) at=0
.meas tran ns find v(pad) at=3n
.meas tran ps find v(pad) at=3000p
.meas tran dns deriv v(pad) at=3n
.meas tran dps deriv v(pad) at=3000p
.param later=3000.000000000001p nan=3n
.meas tran later find v(pad) at=3000.000000000001p
.meas tran parameter find v(pad) at={later}
.meas tran named find v(pad) at={nan}
.meas tran delayed when v(pad)=0.5 rise=1 td=3n
.meas tran before min v(pad) from=3n to=3000p
.meas tran after max v(pad) from=3000p to=3n
.meas tran tone_rms rms v(tone)
.end",
    );
    b.put(
        "dut.sv",
        "`timescale 1ns/1fs
module sar(output reg rst_n, output reg drive);
initial rst_n = 1'b1;
initial begin drive = 0; #3 drive = 1; end
endmodule",
    );
    b.put(
        "map.json",
        r#"{"d2a":[{"port":"rst_n","node":"rst"},{"port":"drive","node":"pad"}]}"#,
    );
    let output = success(b.cosim("dut.sp", &[]));
    let results: std::collections::BTreeMap<_, _> =
        output.lines().filter_map(|l| l.split_once(" = ")).collect();
    let number = |name: &str| results[name].parse::<f64>().unwrap();
    let rst = column(&mut b.wave("cosim.xwf2"), "v(rst)")[0];
    assert!(rst > 0.9);
    assert!((number("minimum") - rst).abs() < 1e-12);
    assert_eq!(number("initial"), rst);
    assert_eq!(results["phantom"], "unresolved");
    assert_eq!(number("flat"), 0.);
    assert_eq!(number("ns"), number("ps"));
    assert_eq!(number("ns"), number("named"));
    assert_eq!(number("later"), number("parameter"));
    assert_eq!(number("delayed"), 3e-9);
    assert_eq!(number("before"), number("ns"));
    assert!(number("after") > 0.9);
    assert!(number("ns") < 0.01 && number("later") > 0.9);
    assert_eq!(
        (results["dns"], results["dps"]),
        ("unresolved", "unresolved")
    );
    assert!((number("tone_rms") - 0.5_f64.sqrt()).abs() < 1e-4);
}

#[test]
fn resistor_deck_parameter_and_literal_share_the_drive_edge() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "native parameter times
.param edge_t=3ns edge_ps=3000ps
Vdd vdd 0 1
Rpad pad 0 1k
.tran 1n 4n
.meas tran literal find v(pad) at=3n
.meas tran parameter find v(pad) at={edge_t}
.meas tran picoseconds find v(pad) at={edge_ps}
.meas tran window min v(pad) from={edge_t} to=3n",
    );
    b.put(
        "dut.sv",
        "`timescale 1ns/1fs
module sar(output reg drive); initial begin drive=0; #3 drive=1; end endmodule",
    );
    b.put("map.json", r#"{"d2a":[{"port":"drive","node":"pad"}]}"#);
    let output = success(b.cosim("dut.sp", &[]));
    let readings: std::collections::BTreeMap<_, _> =
        output.lines().filter_map(|l| l.split_once(" = ")).collect();
    assert!(readings["literal"].parse::<f64>().unwrap() < 0.01);
    assert_eq!(readings["literal"], readings["parameter"]);
    assert_eq!(readings["literal"], readings["picoseconds"]);
    assert_eq!(readings["literal"], readings["window"]);
}

#[path = "cosim/mc.rs"]
mod mc;

#[path = "cosim/adc.rs"]
mod adc;

#[path = "cosim/power.rs"]
mod power;

#[path = "cosim/jitter.rs"]
mod jitter;

#[path = "cosim/vams.rs"]
mod vams;

#[cfg(unix)]
#[path = "cosim/vpi.rs"]
mod vpi;
