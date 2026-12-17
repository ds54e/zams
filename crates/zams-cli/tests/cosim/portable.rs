use super::{column, Bench};

#[test]
fn raw_wire_separates_release_from_analog_readback() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "pad\nVdd vdd 0 1\nRpull vdd pad 1k\n.tran 1p 12p\n.end\n",
    );
    let dut = r#"`timescale 1ps/1fs
module sar(inout wire pad);
    reg en = 0;
    assign pad = en ? 1'b0 : 1'bz;
    initial begin #4 en = 1; #4 en = 0; end
    always @(pad) $display("sense %b", pad);
endmodule"#;
    b.put("dut.sv", dut);
    for key in ["io", "inout", "acmi"] {
        b.put(
            "map.json",
            &format!(r#"{{"{key}":[{{"port":"pad","node":"pad","rlo":5,"tr_ps":0}}]}}"#),
        );
        let stdout = b.recording("dut.sp", "sar", key, &["--wave-grid", "uniform"]);
        assert!(stdout.contains("sense 1\nsense 0\nsense 1"), "{stdout}");
        let mut wave = b.wave(&format!("{key}.xwf2"));
        let v = column(&mut wave, "v(pad)");
        assert!(v[2] > 0.99 && v[6] < 0.01 && v[10] > 0.99, "{v:?}");
        assert_eq!(b.bytes("dut.sv"), dut.as_bytes());
    }

    b.put(
        "map.json",
        r#"{"io":[{"out":"pad__out","oe":"pad__oe","in":"pad","node":"pad","rlo":5,"tr_ps":0}]}"#,
    );
    b.put(
        "dut.sv",
        &dut.replace(
            "inout wire pad",
            "input wire pad, output wire pad__out, pad__oe",
        )
        .replace("assign pad =", "assign pad__oe = en; assign pad__out ="),
    );
    b.recording("dut.sp", "sar", "split", &["--wave-grid", "uniform"]);
    for ext in ["events", "xwf2"] {
        for key in ["io", "inout", "acmi"] {
            assert!(
                b.bytes(&format!("{key}.{ext}")) == b.bytes(&format!("split.{ext}")),
                "{key}.{ext}"
            );
        }
    }
}

#[test]
fn portable_array_matches_native_norton_words_and_restart() {
    use zams_solve::{EEDriver, EEnet};
    let b = Bench::new();
    b.put("dut.sp", "pads\nRp p 0 4\nRq q 0 1\n.tran 1p 12p\n.end\n");
    b.put(
        "map.json",
        r#"{"io_udn":[{"port":"pad","nodes":["p","q"]}]}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
import zams_ee_pkg::*;
module sar #(parameter N=2)(inout EEnet pad[0:N-1]);
    reg en = 1;
    assign pad[0] = ee_thv(en, 1.0, 4.0);
    assign pad[1] = ee_isrc(1, 1e16);
    assign pad[1] = zams_ee_pkg::ee_isrc(en, 1e-12);
    assign pad[1] = ee_isrc(1, -1e16);
    assign pad[1] = ee_thv(0, 0.0, -1.0);
    initial begin
        #3 $display("read %g %g %g", pad[0].V, pad[0].G, pad[1].J);
        #4 en <= 0;
    end
endmodule"#,
    );
    let reference = EEnet::resolve(&[
        EEDriver::Host(0.5),
        EEDriver::Current(-1e16),
        EEDriver::Current(1e16),
        EEDriver::Current(1e-12),
    ])
    .unwrap();
    for mode in ["sampled", "event"] {
        let stdout = b.recording(
            "dut.sp",
            "sar",
            mode,
            &["--mode", mode, "--wave-grid", "uniform"],
        );
        assert!(stdout.contains("read 0.5 0.25 1e-12"), "{stdout}");
        let mut wave = b.wave(&format!("{mode}.xwf2"));
        for (port, expected) in [
            ("pad[0]__g", 0.25),
            ("pad[0]__j", 0.25),
            ("pad[1]__g", reference.g),
            ("pad[1]__j", reference.j),
        ] {
            let words = column(&mut wave, &format!("r({port})"));
            assert_eq!(words[3].to_bits(), expected.to_bits());
            assert_eq!(words[9], 0.0);
        }
    }
    b.recording(
        "dut.sp",
        "sar",
        "save",
        &["--wave-grid", "uniform", "--save-at", "4", "pads.ckpt"],
    );
    b.recording(
        "dut.sp",
        "sar",
        "resume",
        &["--wave-grid", "uniform", "--restore", "pads.ckpt"],
    );
    for ext in ["events", "xwf2"] {
        assert!(
            b.bytes(&format!("event.{ext}")) == b.bytes(&format!("resume.{ext}")),
            "{ext}"
        );
    }
}

#[test]
fn portable_invalid_active_drivers_cannot_publish() {
    let b = Bench::new();
    b.put("dut.sp", "pad\nRp p 0 4\n.tran 1p 12p\n.end\n");
    b.put("map.json", r#"{"acmi":[{"port":"pad","node":"p"}]}"#);
    for drive in ["ee_isrc(1'bx,1.0)", "ee_thv(1,1.0,0.0)", "ee_host(0.0)"] {
        b.put(
            "dut.sv",
            &format!("module sar(inout interconnect pad); assign pad = {drive}; endmodule"),
        );
        let out = b.cosim("dut.sp", &[]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains("COSIM-UDN-DRIVER: pad"),
            "{drive}: {err}"
        );
        assert!(!b.0.join("cosim.xwf2").exists() && !b.0.join("cosim.events").exists());
    }
}
