use super::{column, success, Bench};
use std::{path::Path, process::Command};

const DECK: &str = "Differential DAC and charge pump
Vcm cm 0 0.75
Rp p cm 100
Rn n cm 100
Cdiff p n 25f
.tran 0.02p 40p
.meas tran high_leak max i(Vcm)
.meas tran low_leak min i(Vcm)
.end";

const MAP: &str = r#"{"schema_version":3,"structure":{"ports":{
    "d2a_real":[{"node":"p","return":"n","port":"dac","r_ohm":50,"dc_v":0.25,"tr_ps":8}],
    "io_real":[{"node":"p","return":"n","g_out":"g","j_out":"j","v_in":"sense",
                "dc_g":0,"dc_j":0,"tr_ps":4,"levels":[-0.05,0.35]}]
}}}"#;

fn bench() -> Bench {
    let b = Bench::new();
    b.put("dut.sp", DECK);
    b.put("map.json", MAP);
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
module sar(input [63:0] sense, output [63:0] dac,g,j);
    real v = 0.25, pump = 0.0;
    initial begin #2 v=1.0; #6 v=-0.5; #14 v=0.25; end
    initial begin #5 pump=0.004; #6 pump=-0.006; #7 pump=0.0; end
    assign dac=$realtobits(v);
    assign g=$realtobits(0.0);
    assign j=$realtobits(pump);
endmodule"#,
    );
    b
}

fn run(b: &Bench, tag: &str, extra: &[&str]) -> std::process::Output {
    b.cosim(
        "dut.sp",
        &[
            &[
                "--wave-grid",
                "uniform",
                "--wave-out",
                &format!("{tag}.zwf"),
                "--event-log",
                &format!("{tag}.events"),
                "--max-step",
                "0.02p",
            ][..],
            extra,
        ]
        .concat(),
    )
}

fn check_load(b: &Bench, output: &str) {
    let mut wave = b.wave("cold.zwf");
    let p = column(&mut wave, "v(p)");
    let n = column(&mut wave, "v(n)");
    let sense = column(&mut wave, "r(sense)");
    assert_eq!(p.len(), 41);
    assert!((p[0] - n[0] - 0.2).abs() < 1e-12); // 0.25 V DAC into 200 ohms
    assert!((sense[0] - (p[0] - n[0])).abs() < 1e-14);
    assert!(p[8] - n[8] > 0.4 && p[20] - n[20] < -0.05);
    for (p, n) in p.into_iter().zip(n) {
        assert!((p + n - 1.5).abs() < 1e-10, "common-mode shift at {p}, {n}");
    }
    check_leakage(output, 1e-12);
}

fn check_leakage(output: &str, tolerance: f64) {
    for name in ["low_leak", "high_leak"] {
        let amps: f64 = output
            .lines()
            .find_map(|line| line.strip_prefix(&format!("{name} = ")))
            .unwrap()
            .parse()
            .unwrap();
        eprintln!("{name} {amps:.6e} A");
        assert!(amps.abs() < tolerance, "{name} = {amps} A");
    }
}

#[test]
fn floating_dac_and_pump_restore_mid_ramp() {
    let b = bench();
    let cold = success(run(&b, "cold", &[]));
    check_load(&b, &cold);
    // The pump wakes the peer at 5 ps, three ps into the DAC's eight-ps slew.
    let save = run(
        &b,
        "saved",
        &["--save-at", "5ps", "--save-state", "mid.ckpt"],
    );
    assert!(String::from_utf8_lossy(&save.stderr).contains("saved cosim checkpoint at 5 ps"));
    success(save);
    assert!(b.bytes("mid.ckpt").starts_with(b"ZAMSCOSIMCKP5"));
    let mut peers = vec![("icarus", "iverilog".into())];
    peers.extend(super::xezim::binary().map(|p| ("xezim", p)));
    for (backend, exe) in peers {
        let image = format!("{backend}.ckpt");
        success(run(
            &b,
            &format!("{backend}-save"),
            &[
                "--digital-backend",
                backend,
                "--digital-bin",
                exe.to_str().unwrap(),
                "--save-at",
                "5ps",
                "--save-state",
                &image,
            ],
        ));
        let resumed = success(run(
            &b,
            backend,
            &[
                "--digital-backend",
                backend,
                "--digital-bin",
                exe.to_str().unwrap(),
                "--restart",
                &image,
            ],
        ));
        for metric in cold
            .lines()
            .filter(|l| l.contains("_hash=") || l.contains("_leak = "))
        {
            assert!(resumed.lines().any(|l| l == metric), "missing {metric}");
        }
        for ext in ["events", "zwf"] {
            assert_eq!(
                b.bytes(&format!("{backend}.{ext}")),
                b.bytes(&format!("cold.{ext}"))
            );
        }
    }
    b.put(
        "map.json",
        &MAP.replace(r#""return":"n""#, r#""return":"cm""#),
    );
    assert!(!run(&b, "changed", &["--restart", "mid.ckpt"])
        .status
        .success());
}

#[test]
fn floating_drives_conserve_current_under_a_common_mode_swing() {
    let b = bench();
    // With a resistive load the clamp current can be checked to < 1 fA
    // throughout a 10 V common-mode excursion, including both drive reversals.
    let deck = DECK
        .replace("Cdiff p n 25f", "")
        .replace("cm 0 0.75", "cm 0 PWL(0 -5 40p 5)");
    b.put("dut.sp", &deck);
    let output = success(run(&b, "swing", &[]));
    check_leakage(&output, 1e-15);
    let mut wave = b.wave("swing.zwf");
    let p = column(&mut wave, "v(p)");
    let n = column(&mut wave, "v(n)");
    for i in 0..41 {
        let common = 0.5 * (p[i] + n[i]);
        assert!((common - (-5. + i as f64 / 4.)).abs() < 1e-12);
    }
}

#[test]
fn split_receiver_can_override_return_and_returns_are_local() {
    let b = bench();
    b.put(
        "map.json",
        &MAP.replace(r#""v_in":"sense""#, r#""v_in":"sense","ref_node":"cm""#),
    );
    success(run(&b, "override", &[]));
    assert!((column(&mut b.wave("override.zwf"), "r(sense)")[0] - 0.1).abs() < 1e-12);
    b.put("other.sp", "second island\nR1 n 0 1k");
    for (ret, diagnostic) in [
        ("p", "distinct"),
        ("missing", "unknown analog node"),
        ("other.n", "cross-island"),
    ] {
        b.put(
            "map.json",
            &MAP.replacen(
                r#""structure":{"#,
                r#""structure":{"islands":{"other":"other.sp"},"#,
                1,
            )
            .replace(r#""return":"n""#, &format!(r#""return":"{ret}""#)),
        );
        let failed = run(&b, "invalid", &[]);
        assert!(
            !failed.status.success()
                && String::from_utf8_lossy(&failed.stderr).contains(diagnostic),
            "{failed:?}"
        );
    }
}

#[test]
#[ignore = "requires third_party/osdi with ngspice-47"]
fn floating_dac_and_pump_replay_ngspice47() {
    let b = bench();
    let output = success(run(&b, "cold", &[]));
    check_load(&b, &output);
    let mut wave = b.wave("cold.zwf");
    let samples = column(&mut wave, "time_s")
        .into_iter()
        .zip(column(&mut wave, "v(p)"))
        .zip(column(&mut wave, "v(n)"))
        .map(|((t, p), n)| format!("{t:e} {p:e} {n:e}\n"))
        .collect::<String>();
    b.put("samples", &samples);
    let ng = zams_api::clean_canonicalize(&zams_cli::env_compat::bundled_ngspice(
        &zams_cli::env_compat::osdi_dir(None).unwrap(),
    ))
    .unwrap();
    let script = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/cosim/floating_replay.py");
    let result = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .current_dir(&b.0)
        .arg("-B")
        .arg(script)
        .arg(ng)
        .output()
        .unwrap();
    eprint!("{}", success(result));
}
