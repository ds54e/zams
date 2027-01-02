use super::{column, xezim, Bench};

const MAP: &str =
    r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","node":"pad"}]}}}"#;

fn bench() -> Bench {
    let b = Bench::new();
    b.put("dut.sp", "UDN\nRp pad 0 4\n.tran 1p 12p\n.end\n");
    // Exercise native resolution, including child drivers and struct conditionals.
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"portable_udn":false,"ports":{"io_udn":[{"port":"pad","node":"pad"}]}}}"#,
    );
    b
}

#[test]
fn xezim_default_and_native_pads_match_icarus() {
    let Some(bin) = xezim::binary() else { return };
    let b = Bench::new();
    b.put(
        "dut.sp",
        "500 MHz pad\nVdd vdd 0 1.8\nVc clk 0 PULSE(0 1.8 0.5n 10p 10p 0.99n 2n)\nRp pad 0 10k\n.tran 10p 4n\n.end\n",
    );
    let map = r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd","vss":"0"},"ports":{"a2d":[{"port":"clk","node":"clk"}],"io_udn":[{"port":"pad","node":"pad"}]}}}"#;
    for (net, drive) in [
        ("norton_net", "norton_thv(1'b1, clk ? 1.8 : 0.0, 50.0)"),
        ("EEnet", "ee_supply(1'b1, clk ? 1.0 : 0.0, 50.0, 0.0)"),
    ] {
        b.put(
            "dut.sv",
            &format!(
                "`timescale 1ns/1ps\nimport zams_norton_pkg::*;\nmodule sar(input clk, inout {net} pad);\n  assign pad = {drive};\nendmodule\n"
            ),
        );
        b.put("map.json", map);
        let reference = b.trajectory_hash("icarus", "iverilog");
        let run = || b.trajectory_hash("xezim", bin.to_str().unwrap());
        assert_eq!(run(), reference, "{net} default");
        b.put(
            "map.json",
            &map.replace(r#""ports":"#, r#""portable_udn":false,"ports":"#),
        );
        assert_eq!(run(), reference, "{net} native");
    }
}

#[test]
fn dac_64_legs_match_io_real_and_restore_bit_for_bit() {
    let Some(bin) = xezim::binary() else { return };
    let b = bench();
    let args = [
        "--digital-backend",
        "xezim",
        "--digital-bin",
        bin.to_str().unwrap(),
        "--sync",
        "auto",
    ];
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module leg(inout norton_net p, input en);
    assign p = norton_thv(en, 1.0, 64.0);
endmodule
module sar(interconnect pad);
    reg [63:0] code = '1;
    initial begin
        #3 code <= 0;
        #3 code <= 64'hffffffff;
        #3 code <= 64'h7777777777777777;
    end
    for (genvar k=0; k<64; k++) begin: legs
        leg l(pad,code[k]);
    end
    always @(pad.V) $display("readback %h", $realtobits(pad.V));
endmodule"#,
    );
    let run =
        |name, extra: &[&str]| b.recording("dut.sp", "sar", name, &[&args[..], extra].concat());
    let stdout = run("cold", &[]);
    for value in [0.8_f64, 0., 2. / 3., 0.75] {
        assert!(
            stdout.contains(&format!("readback {:016x}", value.to_bits())),
            "{stdout}"
        );
    }
    run("saved", &["--save-at", "4ps", "--save-state", "dac.ckpt"]);
    run("resume", &["--restart", "dac.ckpt"]);
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"io_real":[{"sense_port":"pad","node":"pad","g_port":"pad__g","j_port":"pad__j"}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
module sar(input [63:0] pad, output [63:0] pad__g, pad__j);
    real g = 1.0;
    initial begin #3 g=0.0; #3 g=0.5; #3 g=0.75; end
    assign pad__g=$realtobits(g);
    assign pad__j=$realtobits(g);
endmodule"#,
    );
    b.recording("dut.sp", "sar", "packed", &args[..4]);
    for ext in ["zwf", "events"] {
        let oracle = b.bytes(&format!("packed.{ext}"));
        for name in ["cold", "saved", "resume"] {
            assert!(b.bytes(&format!("{name}.{ext}")) == oracle, "{name}.{ext}");
        }
    }
}

#[test]
fn all_driver_permutations_preserve_picoamp_residual() {
    let Some(bin) = xezim::binary() else { return };
    let drivers = [
        "norton_thv(1,8e16,8.0)",
        "norton_isrc(1,-1e16)",
        "norton_isrc(1,1e-12)",
        "norton_thv(1,0.0,4.0)",
    ];
    let mut count = 0;
    for mut n in 0..24 {
        let b = bench();
        let mut remaining = drivers.to_vec();
        let mut sv = String::from("import zams_norton_pkg::*; module sar(inout norton_net pad);\n");
        while !remaining.is_empty() {
            let m = remaining.len();
            let driver = remaining.remove(n % m);
            n /= m;
            sv.push_str(&format!("assign pad={driver};\n"));
        }
        b.put("dut.sv", &format!("{sv}endmodule"));
        b.recording(
            "dut.sp",
            "sar",
            "dac",
            &[
                "--digital-backend",
                "xezim",
                "--digital-bin",
                bin.to_str().unwrap(),
                "--mode",
                "sampled",
            ],
        );
        let mut wave = b.wave("dac.zwf");
        for (label, expected) in [("r(pad__j)", 1e-12_f64), ("r(pad__g)", 0.375)] {
            let samples = column(&mut wave, label);
            assert_eq!(samples.len(), 13);
            assert!(
                samples.iter().all(|x| x.to_bits() == expected.to_bits()),
                "{sv} {samples:?}"
            );
        }
        count += 1;
    }
    assert_eq!(count, 24);
}

#[test]
fn malformed_drivers_cannot_publish() {
    let Some(bin) = xezim::binary() else { return };
    for drive in [
        "norton_thv(1,0.0,0.0)",
        "norton_thv(1,2.0,-1.0)",
        "norton_thv(1,1.0,$bitstoreal(64'h7ff8000000000000))",
        "norton_isrc(1,$bitstoreal(64'h7ff8000000000000))",
        "norton_thv(1'bx,1.0,1.0)",
        "norton_isrc(1'bz,1.0)",
        "norton_host(0.0)",
    ] {
        let b = bench();
        b.put(
            "dut.sv",
            &format!(
                "import zams_norton_pkg::*; module sar(inout norton_net pad); assign pad={drive}; endmodule"
            ),
        );
        let out = b.cosim(
            "dut.sp",
            &[
                "--digital-backend",
                "xezim",
                "--digital-bin",
                bin.to_str().unwrap(),
            ],
        );
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains("COSIM-UDN-DRIVER"),
            "{drive}: {err}"
        );
        for file in ["cosim.zwf", "cosim.events"] {
            assert!(!b.0.join(file).exists());
        }
    }
}

fn reject_ternary(bin: &str, map: &str, expected: &str) {
    let b = bench();
    b.put("map.json", map);
    b.put(
        "dut.sv",
        r#"import zams_norton_pkg::*;
module sar(inout norton_net pad);
    assign pad = 1 ? norton_thv(1,1.0,4.0) : norton_isrc(0,0.0);
endmodule"#,
    );
    let out = b.cosim(
        "dut.sp",
        &["--digital-backend", "xezim", "--digital-bin", bin],
    );
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        out.status.code() == Some(3) && err.contains(expected),
        "{err}"
    );
    assert!(!b.0.join("cosim.zwf").exists() && !b.0.join("cosim.events").exists());
}

#[test]
fn struct_ternary_requires_known_native_xezim() {
    reject_ternary("./absent", MAP, "COSIM-RUNNER-MISSING");
    let Some(bin) = xezim::binary() else { return };
    reject_ternary(bin.to_str().unwrap(), MAP, "COSIM-UDN-TERNARY");
    reject_ternary(
        bin.to_str().unwrap(),
        r#"{"schema_version":3,"structure":{"portable_udn":true,"ports":{"io_udn":[{"port":"pad","node":"pad"}]}}}"#,
        "COSIM-UDN-TERNARY",
    );
}

#[cfg(unix)]
#[test]
fn struct_ternary_rejects_old_unknown_and_failed_version_probes() {
    let b = bench();
    let bin = b.0.join("xezim");
    for (version, status) in [
        ("0.11.7", 0),
        ("0.11.99", 0),
        ("unknown", 0),
        ("0.12.0-rc1", 0),
        ("0.12.0", 1),
    ] {
        super::executable::write(
            &bin,
            &format!(
                "#!/bin/sh\necho 'xezim version {version}'\necho 'tag 0.12.0'\nexit {status}\n"
            ),
        )
        .unwrap();
        reject_ternary(bin.to_str().unwrap(), MAP, "COSIM-XEZIM-VERSION");
    }
}

#[test]
fn ternary_release_matches_enabled_voltage_source() {
    check_ternary_parity(
        "assign pad = en ? norton_thv(1,1.0,4.0) : norton_isrc(0,0.0);",
        "assign pad = norton_thv(en,1.0,4.0);",
        0.0,
    );
}

#[test]
fn ternary_source_selection_matches_complementary_enables() {
    check_ternary_parity(
        "assign pad = en ? norton_thv(1,1.0,4.0) : norton_isrc(1,-0.25);",
        "assign pad = norton_thv(en,1.0,4.0); assign pad = norton_isrc(!en,-0.25);",
        -1.0,
    );
}

fn check_ternary_parity(ternary: &str, enabled: &str, low_voltage: f64) {
    let Some(bin) = xezim::binary() else { return };
    let b = bench();
    let args = [
        "--digital-backend",
        "xezim",
        "--digital-bin",
        bin.to_str().unwrap(),
        "--sync",
        "auto",
        "--wave-grid",
        "uniform",
    ];
    for (name, driver) in [("ternary", ternary), ("enabled", enabled)] {
        b.put(
            "dut.sv",
            &format!(
                r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module sar(inout norton_net pad);
    reg en = 1;
    initial begin #3 en = 0; #6 en = 1; end
    {driver}
endmodule"#
            ),
        );
        b.recording("dut.sp", "sar", name, &args);
    }
    // With a 4 ohm load, check both branches and the return to the first.
    let v = column(&mut b.wave("ternary.zwf"), "r(pad)");
    assert_eq!([v[1], v[5], v[11]], [0.5, low_voltage, 0.5]);
    for ext in ["zwf", "events"] {
        assert!(
            b.bytes(&format!("ternary.{ext}")) == b.bytes(&format!("enabled.{ext}")),
            "{ternary}: {ext} differs"
        );
    }
}

#[test]
fn scalar_port_and_backend_guards_precede_launch() {
    let b = bench();
    let reject = |backend, diag: &str| {
        let bin = if backend == "xezim" {
            b.version_only_xezim()
        } else {
            "./absent"
        };
        let out = b.cosim(
            "dut.sp",
            &["--digital-backend", backend, "--digital-bin", bin],
        );
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success() && err.contains(diag), "{err}");
    };
    b.put("dut.sv", "module sar(inout norton_net pad); endmodule");
    reject("icarus", "COSIM-UDN-BACKEND");
    for port in [
        "inout wire pad",
        "input norton_net pad",
        "inout norton_net pad[2]",
        "interconnect [3:0] pad",
        "inout norton_net other",
    ] {
        b.put("dut.sv", &format!("module sar({port}); endmodule"));
        reject("xezim", "COSIM-UDN-PORT");
    }
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","node":"pad"}],"a2d_real":[{"port":"other","node":"pad"}]}}}"#,
    );
    for port in [
        "inout norton_net other",
        "input interconnect other",
        "inout wire other",
    ] {
        b.put(
            "dut.sv",
            &format!("module sar(inout norton_net pad,{port}); endmodule"),
        );
        reject("xezim", "COSIM-INOUT");
    }
}

#[cfg(unix)]
#[test]
fn command_peer_without_runtime_canary_is_rejected() {
    use std::{fs, os::unix::fs::PermissionsExt};
    let b = bench();
    b.put(
        "dut.sv",
        "module sar(inout zams_norton_pkg::norton_net pad); endmodule",
    );
    b.put("peer", "#!/bin/sh\necho 'ZAMS_COSIM 0'\n");
    fs::set_permissions(b.0.join("peer"), fs::Permissions::from_mode(0o700)).unwrap();
    let out = b.cosim(
        "dut.sp",
        &["--digital-backend", "sv-cmd", "--digital-bin", "./peer"],
    );
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("COSIM-UDN-BACKEND"));
    assert!(!b.0.join("cosim.zwf").exists());
}

#[test]
fn mixed_ports_preserve_compensation_and_independent_host_voltages() {
    let Some(bin) = xezim::binary() else { return };
    let b = bench();
    b.put(
        "dut.sp",
        "mixed\nRp pad 0 2\nRq q 0 4\nRr r 0 1\n.tran 1p 4p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","node":"pad"},{"port":"q","node":"q"}],
        "io_real":[{"g_out":"g","j_out":"j","v_in":"v","node":"r"}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module other(interconnect pad); endmodule
module sar(inout interconnect pad, q, output [63:0] g,j, input [63:0] v);
    assign pad=norton_isrc(1,1.0);
    assign pad=norton_isrc(1,1e-16);
    assign pad=norton_isrc(1,1e-16);
    assign q=norton_thv(1,1.0,4.0);
    assign g=0;
    assign j=$realtobits(0.125);
    initial #3 $display("mixed %h %h %h", $realtobits(pad.V), $realtobits(q.V), v);
endmodule"#,
    );
    let stdout = b.recording(
        "dut.sp",
        "sar",
        "mixed",
        &[
            "--digital-backend",
            "xezim",
            "--digital-bin",
            bin.to_str().unwrap(),
        ],
    );
    assert!(
        stdout.contains("mixed 4000000000000001 3fe0000000000000 3fc0000000000000"),
        "{stdout}"
    );
}

#[test]
fn array_guards_before_launch() {
    let b = bench();
    let reject = |port: &str, map: &str| {
        b.put("map.json", map);
        b.put("dut.sv", &format!("module sar({port}); endmodule"));
        let out = b.cosim(
            "dut.sp",
            &[
                "--digital-backend",
                "xezim",
                "--digital-bin",
                b.version_only_xezim(),
            ],
        );
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains("COSIM-UDN-PORT"),
            "{port}: {err}"
        );
        assert!(!b.0.join("cosim.zwf").exists() && !b.0.join("cosim.events").exists());
    };
    let map = r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","nodes":["pad","pad"]}]}}}"#;
    for shape in [
        "",
        "[2]",
        "[1:0]",
        "[1:2]",
        "[0:2]",
        "[0:1][0:1]",
        "[]",
        "[0:$]",
        "[int]",
    ] {
        reject(&format!("inout norton_net pad{shape}"), map);
    }
    for port in [
        "inout norton_net [0:1] pad",
        "input norton_net pad[0:1]",
        "inout wire pad[0:1]",
        "inout norton_net pad[0:1], input __zams_norton_pad_1_v",
    ] {
        reject(port, map);
    }
    // Native arrays use a different name for the injected host voltage.
    reject(
        "inout norton_net pad[0:1], input __zams_pad_1",
        &map.replace(r#""ports":"#, r#""portable_udn":false,"ports":"#),
    );
    let port = "inout norton_net pad[0:1]";
    reject(
        port,
        r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","node":"pad","nodes":["pad","pad"]}]}}}"#,
    );
    reject(
        port,
        r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","node":"pad"},{"port":"pad[0]","node":"pad"}]}}}"#,
    );
    for nodes in [String::new(), vec![r#""pad""#; 257].join(",")] {
        reject(
            port,
            &format!(
                r#"{{"schema_version":3,"structure":{{"ports":{{"io_udn":[{{"port":"pad","nodes":[{nodes}]}}]}}}}}}"#
            ),
        );
    }
    for index in ["0", "2", "-1", "i"] {
        reject(
            port,
            &format!(
                r#"{{"schema_version":3,"structure":{{"ports":{{"io_udn":[{{"port":"pad[0]","node":"pad"}},{{"port":"pad[{index}]","node":"pad"}}]}}}}}}"#
            ),
        );
    }
}

#[test]
fn array_limit_readback_and_resolution() {
    let Some(bin) = xezim::binary() else { return };
    let b = bench();
    let mut deck = String::from("array\nRx x 0 1\n");
    let mut nodes = Vec::new();
    for i in 0..256 {
        deck.push_str(&format!("R{i} n{i} 0 1\n"));
        nodes.push(format!("n{i}"));
    }
    b.put("dut.sp", &format!("{deck}.tran 1p 3p\n.end"));
    b.put(
        "map.json",
        &format!(r#"{{"schema_version":3,"structure":{{"ports":{{"io_udn":[{{"port":"bus","nodes":{nodes:?}}},{{"port":"x","node":"x"}}]}}}}}}"#),
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module sar #(parameter int N=256) (inout interconnect bus[0:N-1], x);
    assign x=norton_isrc(1,-1.0);
    for (genvar k=0;k<256;k++) begin
        assign bus[k]=norton_isrc(1,k+0.5);
        assign bus[k]=norton_thv(1,0.5,1.0);
    end
    initial #2 $display("read %g %g %g",bus[0].V,bus[255].V,x.V);
endmodule"#,
    );
    let stdout = b.recording(
        "dut.sp",
        "sar",
        "array",
        &[
            "--digital-backend",
            "xezim",
            "--digital-bin",
            bin.to_str().unwrap(),
            "--mode",
            "sampled",
        ],
    );
    assert!(stdout.contains("read 0.5 128 -1"), "{stdout}");
    let mut wave = b.wave("array.zwf");
    for i in 0..256 {
        let j = (i + 1) as f64;
        for (suffix, value) in [("", j / 2.), ("__g", 1.), ("__j", j)] {
            assert_eq!(column(&mut wave, &format!("r(bus[{i}]{suffix})"))[2], value);
        }
    }
}

#[test]
fn array_invalid_driver_reports_element() {
    let Some(bin) = xezim::binary() else { return };
    let b = bench();
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"p","nodes":["pad","pad"]}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"import zams_norton_pkg::*;
module sar(inout norton_net p[0:1]);
    assign p[0]=norton_isrc(1,1.0);
    assign p[1]=norton_thv(1,1.0,-1.0);
endmodule"#,
    );
    let out = b.cosim(
        "dut.sp",
        &[
            "--digital-backend",
            "xezim",
            "--digital-bin",
            bin.to_str().unwrap(),
        ],
    );
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && err.contains("COSIM-UDN-DRIVER: p[1]"),
        "{err}"
    );
    assert!(!b.0.join("cosim.zwf").exists() && !b.0.join("cosim.events").exists());
}

#[test]
fn dual_ldo_linear_ngspice47() {
    dual_ldo(false);
}

#[test]
fn dual_ldo_psp103_ngspice47() {
    dual_ldo(true);
}

fn dual_ldo(cmos: bool) {
    use std::{fs, path::Path, process::Command};
    let Some(bin) = xezim::binary() else { return };
    let b = Bench::new();
    let bundle = zams_cli::env_compat::osdi_dir(None).unwrap();
    let Some(ng) = [
        zams_cli::env_compat::bundled_ngspice(&bundle),
        "ngspice".into(),
    ]
    .into_iter()
    .find(|ng| {
        Command::new(ng).arg("--version").output().is_ok_and(|out| {
            out.status.success()
                && String::from_utf8_lossy(&out.stdout)
                    .split_whitespace()
                    .any(|s| s == "ngspice-47")
        })
    }) else {
        eprintln!("Skipping dual LDO oracle because ngspice-47 is unavailable");
        return;
    };
    let examples = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/dual_ldo");
    let model = bundle.join("decks/ihp_sg13g2_lv_flat.mod");
    let load = |file: &str| {
        fs::read_to_string(examples.join(file))
            .unwrap()
            .replace("@MODELS@", model.to_str().unwrap())
    };
    let mut args = vec![
        "--digital-backend",
        "xezim",
        "--digital-bin",
        bin.to_str().unwrap(),
        "--wave-grid",
        "uniform",
    ];
    let mut probes = vec!["out", "vss"];
    let name = if cmos {
        if !bundle.exists() {
            eprintln!("Set ZAMS_OSDI_DIR to the SG13G2 PSP103 bundle to run this oracle");
            return;
        }
        fs::copy(bundle.join("osdi/psp103.osdi"), b.0.join("psp103.osdi")).unwrap();
        args.extend(["--osdi", "./psp103.osdi"]);
        probes.extend(["y", "gate"]);
        b.put("dut.sp", &load("cmos.sp.in"));
        b.put("oracle.sp", &load("cmos.ngspice.in"));
        "cmos"
    } else {
        b.put("dut.sp", &load("linear.sp"));
        b.put("oracle.sp", &load("linear.ngspice"));
        "linear"
    };
    b.put("dut.sv", &load("mux.sv"));
    b.put(
        "map.json",
        &load("mux.json").replace(r#"["out","vss"]"#, &format!("{probes:?}")),
    );
    b.put("controls.inc", &load("controls.inc"));
    // Solve the independent circuit before any SV frames or waves exist.
    let spice = |args: &[&str]| {
        super::success(
            Command::new(&ng)
                .current_dir(&b.0)
                .args(args)
                .output()
                .unwrap(),
        )
    };
    let report = spice(&["-b", "oracle.sp"]);
    assert!(report.contains("ngspice-47 done"), "{report}");
    let run = |id: &str, threads: &str, extra: &[&str]| {
        let out = b.cosim_top(
            "dut.sp",
            "mux",
            &[
                args.as_slice(),
                &[
                    "--threads",
                    threads,
                    "--wave-out",
                    &format!("{id}.zwf"),
                    "--event-log",
                    &format!("{id}.events"),
                ],
                extra,
            ]
            .concat(),
        );
        let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
        let stdout = super::success(out);
        if extra.first() == Some(&"--save-at") {
            let cut = stderr
                .lines()
                .find_map(|l| l.strip_prefix("saved cosim checkpoint at "))
                .unwrap()
                .strip_suffix(" ps")
                .unwrap()
                .parse::<usize>()
                .unwrap();
            let window = match extra[1].strip_suffix("ps").unwrap_or(extra[1]) {
                "50" => 50..60,    // B still slewing
                "80" => 80..100,   // both fully on
                "205" => 205..220, // both released
                _ => unreachable!(),
            };
            assert!(window.contains(&cut), "{stderr}");
        }
        let metric = |key: &str| {
            stdout
                .lines()
                .find_map(|l| l.strip_prefix(key))
                .unwrap()
                .to_owned()
        };
        let intervals = metric("conservation_intervals=").parse::<u64>().unwrap();
        // Two regulators, two KCL rows and two subintervals per step.
        let steps = metric("committed_steps=").parse::<u64>().unwrap();
        assert!(steps > 0 && intervals >= steps * 8 && intervals.is_multiple_of(8));
        let audit = [("v", 1e-12), ("i", 1e-12), ("q", 1e-24), ("e", 1e-24)].map(|(field, tol)| {
            let residual = metric(&format!("conservation_r_{field}="))
                .parse::<f64>()
                .unwrap();
            assert!((0.0..tol).contains(&residual), "{field} {residual}");
            residual.to_bits()
        });
        if id == "cold" {
            let sensed = column(&mut b.wave("cold.zwf"), "r(ldo[0])")[76].to_bits();
            assert!(
                stdout.contains(&format!("overlap {sensed:016x} {sensed:016x}")),
                "{stdout}"
            );
        }
        if id != "cold" {
            for ext in ["zwf", "events"] {
                assert!(
                    b.bytes(&format!("{id}.{ext}")) == b.bytes(&format!("cold.{ext}")),
                    "{name} {id}.{ext} differs"
                );
            }
        }
        (
            intervals,
            audit,
            metric("committed_trajectory_hash="),
            metric("event_log_hash="),
        )
    };
    let cold = run("cold", "1", &[]);
    let mut wave = b.wave("cold.zwf");
    let time = column(&mut wave, "time_s");
    let values: Vec<_> = probes
        .iter()
        .map(|p| column(&mut wave, &format!("v({p})")))
        .collect();
    let data = fs::read_to_string(b.0.join(format!("{name}.dat"))).unwrap();
    assert_eq!((time.len(), data.lines().count()), (321, 321));
    let sensed = column(&mut wave, "r(ldo[0])");
    assert_eq!(sensed, column(&mut wave, "r(ldo[1])"));
    let mut max_error = 0_f64;
    for (i, line) in data.lines().enumerate() {
        let row: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(row.len(), probes.len() + 1);
        assert_eq!(time[i], i as f64 * 1e-12);
        assert!((time[i] - row[0]).abs() < 1e-21);
        let rail = values[0][i] - values[1][i];
        assert!(
            (sensed[i] - rail).abs() <= 0.005,
            "{name} readback at {i} ps"
        );
        let differential = rail - (row[1] - row[2]);
        for error in values
            .iter()
            .zip(&row[1..])
            .map(|(v, r)| v[i] - r)
            .chain([differential])
        {
            assert!(error.abs() < 1e-6, "{name} {i} ps error {error:e}");
            max_error = max_error.max(error.abs());
        }
    }
    eprintln!("{name} worst ngspice-47 error {max_error:e} V");
    if cmos {
        assert!(values[2][0] > 1.2 && values[2][170] < 0.4 && values[2][320] > 1.);
    }
    assert!(values[1][0] > 0.1 && (values[1][0] - values[1][220]).abs() > 1e-3);
    assert!(values[0][200] > values[0][230] && values[0][230] > 0.9);
    for (k, on, off, r, v) in [(0, 240, 100, 16., 1.2), (1, 40, 160, 32., 1.05)] {
        let g = column(&mut wave, &format!("r(ldo[{k}]__g)"));
        let j = column(&mut wave, &format!("r(ldo[{k}]__j)"));
        for i in 0..321 {
            let enabled = if k == 0 {
                i < off || i >= on
            } else {
                (on..off).contains(&i)
            };
            assert_eq!(
                (g[i], j[i]),
                if enabled { (1. / r, v / r) } else { (0., 0.) }
            );
        }
    }
    assert_eq!(run("parallel", "20", &[]), cold);
    for threads in ["1", "20"] {
        for cut in ["50", "80", "205"] {
            let id = format!("t{threads}_{cut}");
            let file = format!("{id}.ckp");
            assert_eq!(
                run(
                    &id,
                    threads,
                    &["--save-at", &format!("{}ps", cut), "--save-state", &file]
                ),
                cold
            );
            assert_eq!(run(&format!("r{id}"), threads, &["--restart", &file]), cold);
        }
    }
}
