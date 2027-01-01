#[path = "../support/v0270.rs"]
mod support;
use std::process::Command;
use support::Bench;

fn fixture() -> Bench {
    let b = Bench::new();
    b.put("dut.sp", include_str!("../cosim/sar.cir"));
    b.put(
        "dut.sv",
        include_str!("../cosim/sar.sv")
            .replace("module sar(", "module sar(input wire sel, ")
            .replace("#10 trial[0] = cmp;", "#10 trial[0] = sel ? 1'b0 : cmp;")
            .replace(
                "    initial begin",
                r#"    initial begin $dumpfile("trace.vcd"); $dumpvars(0,sar); end
    always @(posedge sel) if ($time == 37) $fatal(1,"branch failure");
    initial begin"#,
            ),
    );
    b.put(
        "map.json",
        include_str!("../cosim/map.json").replace(
            "\"ports\": {",
            r#""ports": {"host":[{"port":"sel","width":1,"init":"0"}],"#,
        ),
    );
    b.ok(
        "saved",
        &[
            "--threads",
            "1",
            "--save-at",
            "19ps",
            "--save-state",
            "image",
        ],
    );
    for i in 0..16 {
        b.put(
            &format!("{i}.dtl"),
            format!("#zams.dtl/1 tick_fs=1000\n{} sel 1\n", 21 + i),
        );
    }
    b
}
fn manifest(names: &[usize]) -> String {
    let branches = names
        .iter()
        .map(|n| format!(r#"{{"name":"b{n}","stim":"{n}.dtl"}}"#))
        .collect::<Vec<_>>()
        .join(",");
    format!(
        r#"{{"schema":"zams.branches/1","checkpoint":"image","cosim":{{"--netlist":"dut.sp","--sv":"dut.sv","--connect":"map.json","--top":"sar","--digital-backend":"icarus"}},"branches":[{branches}]}}"#
    )
}
fn run(b: &Bench, names: &[usize], out: &str, threads: &str, code: i32) -> String {
    b.put("study.json", manifest(names));
    let result = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&b.0)
        .args([
            "study",
            "branches",
            "study.json",
            "--out",
            out,
            "--threads",
            threads,
            "--json",
        ])
        .output()
        .unwrap();
    let text = String::from_utf8(result.stdout).unwrap();
    assert_eq!(
        result.status.code(),
        Some(code),
        "{text} {}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(text.contains("\"schema\":\"zams.result/3\""));
    text
}
#[test]
fn isolated_fanout_is_order_and_thread_independent() {
    let b = fixture();
    let mut names = (0..16).collect::<Vec<_>>();
    for threads in ["1", "4", "12", "20"] {
        let text = run(&b, &names, threads, threads, 0);
        let mut tail = text.as_str();
        for n in &names {
            tail = tail.split_once(&format!("\"name\":\"b{n}\"")).unwrap().1;
            let dir = format!("{threads}/b{n}");
            assert!(b.bytes(&format!("{dir}/trace.vcd")).len() > 100);
            for ext in ["events", "zwf", "fst"] {
                let file = format!("b{n}/cosim.{ext}");
                assert!(
                    b.bytes(&format!("{threads}/{file}")) == b.bytes(&format!("1/{file}")),
                    "{threads}/{file}"
                );
            }
            assert!(String::from_utf8(b.bytes(&format!("{dir}/result.json")))
                .unwrap()
                .contains("\"effective_edges\":1"));
        }
        names.rotate_left(5);
        names.reverse();
    }
}
#[test]
fn failed_peer_does_not_cancel_siblings() {
    let b = fixture();
    b.put("0.dtl", "#zams.dtl/1 tick_fs=1000\n37 sel 1\n");
    let text = run(&b, &(0..16).collect::<Vec<_>>(), "out", "4", 4);
    assert_eq!(text.matches("\"exit_code\":0").count(), 15);
    for n in 1..16 {
        assert!(!b.bytes(&format!("out/b{n}/cosim.zwf")).is_empty());
    }
}
#[test]
fn invalid_manifests_and_bad_stimulus() {
    let b = fixture();
    run(&b, &[0, 0], "dup", "4", 3);
    b.put("0.dtl", "#zams.dtl/1 tick_fs=1000\n21 cmp 0\n");
    let text = run(&b, &[0, 1], "out", "4", 3);
    assert!(text.contains("\"exit_code\":0"));
    let text = run(&b, &[1], "out", "1", 6);
    assert!(text.contains("\"exit_code\":6"));
}

#[test]
fn branch_fopen_reads_match_the_parent_and_enforce_the_dut_limit() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "load\nVdd vdd 0 1\nR1 q 0 1k\n.tran 10p 8n\n.meas tran vq FIND v(q) AT=7.5n\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
            "host":[{"port":"code","width":4,"init":"0010"}],
            "d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1ps
module sar(input [3:0] code, output reg q);
    integer f, n, k;
    initial begin
        q = 0;
        f = $fopen("data/stim.txt", "r");
        n = $fscanf(f, "%d", k);
        $fclose(f);
        #6000 q = k[0];
        if (code > k) $error("code %0d above %0d", code, k);
        f = $fopen("private.log", "w");
        $fclose(f);
    end
endmodule"#,
    );
    std::fs::create_dir(b.0.join("data")).unwrap();
    b.put("data/stim.txt", "5\n");
    b.put("0.dtl", "#zams.dtl/1 tick_fs=1000\n");
    b.put("1.dtl", "#zams.dtl/1 tick_fs=1000\n5500 code 1010\n");
    b.ok(
        "saved",
        &[
            "--threads",
            "1",
            "--save-at",
            "3000ps",
            "--save-state",
            "image",
        ],
    );
    // A write-only file need not exist before a branch starts.
    std::fs::remove_file(b.0.join("private.log")).unwrap();
    for threads in ["1", "4", "8"] {
        let report = run(&b, &[0, 1], threads, threads, 4);
        assert!(report.contains(r#""vq":0.9523809523809523"#), "{report}");
        for i in [0, 1] {
            assert_eq!(b.bytes(&format!("{threads}/b{i}/data/stim.txt")), b"5\n");
        }
        let log = b.bytes(&format!("{threads}/b1/stderr.log"));
        assert!(String::from_utf8_lossy(&log).contains("code 10 above 5"));
        for ext in ["events", "zwf"] {
            assert_eq!(
                b.bytes(&format!("{threads}/b0/cosim.{ext}")),
                b.bytes(&format!("saved.{ext}"))
            );
        }
    }
    std::fs::remove_file(b.0.join("data/stim.txt")).unwrap();
    let missing = run(&b, &[0], "missing", "1", 3);
    assert!(missing.contains("stim.txt"), "{missing}");
    assert!(!b.0.join("missing/b0").exists());
}

#[test]
fn relative_rom_is_verified_in_private_cwd() {
    let b = fixture();
    let src = String::from_utf8(b.bytes("dut.sv")).unwrap().replace(
        "    initial begin $dumpfile",
        r#"    reg [7:0] mem[0:0]; initial $readmemh("data.hex",mem);
    initial begin $dumpfile"#,
    );
    b.put("dut.sv", src);
    b.put("data.hex", "00\n");
    std::fs::remove_file(b.0.join("image")).unwrap();
    b.ok(
        "saved",
        &[
            "--threads",
            "1",
            "--save-at",
            "19ps",
            "--save-state",
            "image",
        ],
    );
    run(&b, &[0, 1], "good", "4", 0);
    assert_eq!(b.bytes("good/b1/data.hex"), b"00\n");
    b.put("data.hex", "01\n");
    let text = run(&b, &[0, 1], "bad", "4", 3);
    assert!(text.contains("peer_sha256 mismatch"), "{text}");
}

#[test]
fn study_propagates_check_verdicts_and_usage() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1ps\nmodule sar(input [63:0] v);endmodule",
    );
    b.put(
        "dut.sp",
        "ramp\nVref ref 0 0.25\nV1 out ref PWL(0 0 10p 1)\n.tran 1p 10p\n.end\n",
    );
    b.put("0.dtl", "#zams.dtl/1 tick_fs=1000\n");
    let map = |limit: &str| {
        format!(
            r#"{{"schema_version":3,"structure":{{"ports":{{"a2d_real":[{{"port":"v","node":"out","ref_node":"ref","delta_abs":2}}]}}}},"checks":{{"rnm_drift":[{{"port":"v","max_v":{limit}}}]}}}}"#
        )
    };
    b.put("map.json", map("1.1"));
    b.ok(
        "saved",
        &[
            "--threads",
            "1",
            "--save-at",
            "0ps",
            "--save-state",
            "image",
        ],
    );
    for (limit, out, code) in [("0.99", "fail", 1), ("1", "uncertain", 5)] {
        b.put("map.json", map(limit));
        run(&b, &[0], out, "1", code);
    }
    run(&b, &[0], "invalid", "0", 2);
}
