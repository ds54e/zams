use std::{
    fs::{self, File},
    path::PathBuf,
    process::{Command, Output},
    time::{SystemTime, UNIX_EPOCH},
};
use zams_cli::xwf2::Reader;

struct Bench(PathBuf);
impl Bench {
    fn new() -> Self {
        let ns = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join(format!("zams cosim {}-{ns}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        Self(dir)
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
        self.run(
            &[
                &[
                    "cosim",
                    "--netlist",
                    circuit,
                    "--sv",
                    "dut.sv",
                    "--top",
                    "sar",
                    "--connect",
                    "map.json",
                ][..],
                extra,
            ]
            .concat(),
        )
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
    success(b.cosim("rails.scs", &[]));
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
    success(b.cosim("wide.cir", &[]));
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

#[test]
fn combinational_drive_uses_this_ticks_senses_including_at_startup() {
    let b = Bench::new();
    inverter(&b);
    let stdout = success(b.cosim("inverter.cir", &[]));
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
    success(b.cosim("inverter.cir", &[]));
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
fn included_headers_survive_either_output_path() {
    let b = Bench::new();
    inverter(&b);
    let dut = b.bytes("dut.sv");
    b.put("dut.sv", "`include \"outer.svh\"");
    b.put("outer.svh", "`include \"inner.svh\"");
    fs::write(b.0.join("inner.svh"), &dut).unwrap();
    for flag in ["--event-log", "--wave", "--wave-out"] {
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
            &["--sv-backend", "cmd", "--sv-bin", "./backend"],
        )
    };
    assert!(success(run()).contains("received EOF"));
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
        ("--parasitics", "absent.dspf", "No such file"),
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
    success(b.cosim("inverter.cir", &[]));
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
    b.put("corner.sp", "interior corner\nVdd vdd 0 1\nVctrl ctrl 0 PWL(0 1 4.5p -1 8p 1)\nRbad vdd 0 r='1k*v(ctrl)'\n.tran 1p 20p");
    let out = b.cosim("corner.sp", &[]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success()
            && err.contains("rbad: behavioral resistance must be finite and positive")
            && err.contains("at t=4.5e-12"),
        "{err}"
    );
}
