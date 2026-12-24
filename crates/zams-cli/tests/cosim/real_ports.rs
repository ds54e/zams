use super::{column, Bench};

fn check_real_ports(backend: &str, bin: &str) {
    let b = Bench::new();
    b.put(
        "gain.sp",
        "Real gain\nVin n 0 1.0000000000000002\nRload a 0 10\n.tran 1p 8p\n.end\n",
    );
    // Reverse declaration order to check named binding. The delayed gain change
    // must wake the event harness even though there are no logic outputs.
    for (style, ports) in [
        ("ansi", "(output real drive, input real sense);"),
        ("realtime", "(output realtime drive, input realtime sense);"),
        (
            "split",
            "(drive, sense); output drive; input real sense; real drive;",
        ),
    ] {
        b.put(
            "dut.sv",
            &format!(
                r#"`timescale 1ps/1fs
module sar{ports}
    reg invert = 0;
    initial #3.25 invert <= 1;
    always @* drive = invert ? -sense : sense;
endmodule"#
            ),
        );
        for (mapping, json) in [
            (
                "explicit",
                r#"{"schema_version":3,"structure":{"ports":{"a2d_real":[{"port":"sense","node":"n"}],"d2a_real":[{"port":"drive","node":"a","r_ohm":10}]}}}"#,
            ),
            (
                "acmi",
                r#"{"schema_version":3,"structure":{"ports":{"acmi":[{"port":"sense","node":"n"},{"port":"drive","node":"a","r_ohm":10}]}}}"#,
            ),
        ] {
            b.put("map.json", json);
            for mode in ["event", "sampled"] {
                let id = format!("{backend}-{style}-{mapping}-{mode}");
                b.recording(
                    "gain.sp",
                    "sar",
                    &id,
                    &[
                        "--sv-backend",
                        backend,
                        "--sv-bin",
                        bin,
                        "--mode",
                        mode,
                        "--wave-grid",
                        "uniform",
                    ],
                );
                // The default 1 ps tick rounds the 3.25 ps change up to 4 ps.
                let log = String::from_utf8(b.bytes(&format!("{id}.events"))).unwrap();
                assert!(
                    log.contains("4.0000000000000000\td2a_real\tdrive\tbff0000000000001\n"),
                    "{id}: {log}"
                );
                let mut wave = b.wave(&format!("{id}.xwf2"));
                let drive = column(&mut wave, "r(drive)");
                let pad = column(&mut wave, "v(a)");
                assert_eq!(drive[0].to_bits(), 0x3ff0000000000001, "{id}");
                assert_eq!(drive[4].to_bits(), 0xbff0000000000001, "{id}");
                assert!((pad[2] - 0.5).abs() < 1e-9, "{id}");
                assert!((pad[7] + 0.5).abs() < 1e-9, "{id}");
            }
        }
    }
}

#[test]
fn native_real_icarus() {
    check_real_ports("icarus", "iverilog");
}

#[test]
fn native_real_xezim() {
    if let Some(bin) = super::xezim::binary() {
        check_real_ports("xezim", bin.to_str().unwrap());
    }
}
