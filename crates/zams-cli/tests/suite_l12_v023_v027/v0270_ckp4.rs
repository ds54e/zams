#[path = "../support/v0270.rs"]
mod support;
use support::Bench;
#[path = "../support/xezim.rs"]
mod xezim;

fn fixture(multi: bool) -> Bench {
    let b = Bench::new();
    if multi {
        for name in ["a.sp", "b.sp", "c.sp"] {
            b.put(
                name,
                "island\nVdd vdd 0 1\nR1 pad out 1k\nC1 out 0 10f\n.tran 1p 48p\n.end\n",
            );
        }
        b.put("dut.sv","`timescale 1ps/1ps\nmodule sar(output reg a,b,c,input x,y,z);initial begin {a,b,c}=0;#10 {a,b,c}=7;#20 b=0;end endmodule");
        b.put("map.json",r#"{"schema_version":3,"structure":{"islands":{"aa":"a.sp","bb":"b.sp","cc":"c.sp"},"ports":{"d2a":[{"port":"a","node":"aa.pad"},{"port":"b","node":"bb.pad"},{"port":"c","node":"cc.pad"}],"a2d":[{"port":"x","node":"aa.out"},{"port":"y","node":"bb.out"},{"port":"z","node":"cc.out"}]}}}"#);
    } else {
        b.put("dut.sp", include_str!("../cosim/sar.cir"));
        b.put("dut.sv", include_str!("../cosim/sar.sv"));
        b.put("map.json", include_str!("../cosim/map.json"));
    }
    b
}
#[test]
fn files_and_accounting_match_across_worker_counts() {
    for multi in [false, true] {
        let b = fixture(multi);
        let cold = b.ok("cold", &["--threads", "1"]);
        for workers in ["1", "4", "12", "20"] {
            let path = format!("image{workers}");
            let saved = b.ok(
                "saved",
                &[
                    "--threads",
                    workers,
                    "--save-at",
                    "19ps",
                    "--save-state",
                    &path,
                ],
            );
            assert!(b.bytes(&path).starts_with(b"ZAMSCOSIMCKP5"));
            let resumed = b.ok("resumed", &["--threads", workers, "--restart", &path]);
            for (name, report) in [("saved", saved), ("resumed", resumed)] {
                for ext in ["events", "fst", "zwf"] {
                    assert!(
                        b.bytes(&format!("{name}.{ext}")) == b.bytes(&format!("cold.{ext}")),
                        "{multi} {workers} {name} {ext}"
                    );
                }
                for key in [
                    "ipc_exchanges=",
                    "rollback_count=",
                    "wasted_steps=",
                    "committed_trajectory_hash=",
                    "event_log_hash=",
                ] {
                    let expected = cold.lines().find(|s| s.starts_with(key)).unwrap();
                    assert!(
                        report.lines().any(|line| line == expected),
                        "{report} missing {expected}"
                    );
                }
                assert!(report.contains("branch.t_requested=19"));
                if !multi {
                    assert!(report.contains("branch.t_actual=20"));
                }
            }
        }
    }
}

#[test]
fn damaged_images_are_input_errors() {
    let b = fixture(false);
    b.ok("saved", &["--save-at", "0ps", "--save-state", "image"]);
    let mut image = b.bytes("image");
    let reject = |data: &[u8]| {
        b.put("bad", data);
        let o = b.run("invalid", &["--restart", "bad"]);
        assert_eq!(
            o.status.code(),
            Some(3),
            "{} bytes: {}",
            data.len(),
            String::from_utf8_lossy(&o.stderr)
        );
    };
    let mut pos = b"ZAMSCOSIMCKP5".len() + 64;
    let mut offsets = vec![0, 15, image.len() - 1, image.len() - 128];
    for _ in 0..6 {
        let size = u64::from_le_bytes(image[pos..pos + 8].try_into().unwrap()) as usize;
        offsets.extend([pos, pos + 8]);
        pos += 8 + size;
    }
    for i in offsets {
        image[i] ^= 1;
        reject(&image);
        image[i] ^= 1;
    }
    for n in 0..image.len() {
        reject(&image[..n]);
    }
}

#[test]
fn literal_rom_content_changes_the_peer_digest() {
    let b = fixture(false);
    let sv = include_str!("../cosim/sar.sv").replace(
        "initial begin",
        r#"reg [7:0] mem[0:0];
        initial $readmemh("data.hex",mem);
        initial begin"#,
    );
    b.put("dut.sv", &sv);
    let mut keys = vec![];
    for (i, word) in ["00", "00", "01"].iter().enumerate() {
        b.put("data.hex", word);
        let report = b.ok(
            "save",
            &["--save-at", "19ps", "--save-state", &format!("image{i}")],
        );
        keys.push(
            report
                .lines()
                .find(|line| line.starts_with("branch.peer_sha256="))
                .unwrap()
                .to_owned(),
        );
    }
    assert_eq!(keys[0], keys[1]);
    assert_ne!(keys[0], keys[2]);
    assert_eq!(
        b.run("bad", &["--restart", "image0", "--threads", "4"])
            .status
            .code(),
        Some(3)
    );
    b.put(
        "dut.sv",
        sv.replace("\"data.hex\"", "filename").replace(
            "reg [7:0] mem",
            "reg [63:0] filename=\"data.hex\"; reg [7:0] mem",
        ),
    );
    assert_eq!(
        b.run("bad", &["--save-at", "19ps", "--save-state", "dynamic"])
            .status
            .code(),
        Some(3)
    );
}

#[test]
fn unknown_drive_is_preserved_in_the_prefix() {
    let b = fixture(false);
    b.put(
        "dut.sv",
        include_str!("../cosim/sar.sv").replace("trial = 0;", "trial = 3'bxxx;"),
    );
    b.ok("saved", &["--save-at", "0ps", "--save-state", "image"]);
    b.ok("resumed", &["--restart", "image"]);
    assert!(String::from_utf8(b.bytes("resumed.events"))
        .unwrap()
        .contains("\td2a\ttrial[0]\tx"));
    assert_eq!(b.bytes("saved.fst"), b.bytes("resumed.fst"));
    if let Some(exe) = xezim::binary() {
        let backend = [
            "--digital-backend",
            "xezim",
            "--digital-bin",
            exe.to_str().unwrap(),
        ];
        b.ok(
            "xsave",
            &[
                backend.as_slice(),
                &["--save-at", "0ps", "--save-state", "ximage"],
            ]
            .concat(),
        );
        b.ok(
            "xresume",
            &[backend.as_slice(), &["--restart", "ximage"]].concat(),
        );
        assert_eq!(b.bytes("xsave.fst"), b.bytes("xresume.fst"));
        assert!(String::from_utf8(b.bytes("xresume.events"))
            .unwrap()
            .contains("\td2a\ttrial[0]\tx"));
    }
}
