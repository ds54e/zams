use super::{success, Bench};
use std::{f64::consts::TAU, fmt::Write};

const INPUT: &[&str] = &[
    "--netlist",
    "dut.sp",
    "--sv",
    "dut.sv",
    "--top",
    "dut",
    "--connect",
    "map.json",
];
const MAP: &str = r#"{"schema_version":3,"structure":{"captures":{"adc":{"code":"code","strobe":"ready"}}},"report":{"adc_spectrum":{"samples":64,"bin":15}}}"#;

fn bench() -> (Bench, String) {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "ADC monitor\nVdd vdd 0 1\nRdd vdd 0 1k\n.tran 1p 260p\n.end",
    );
    b.put("map.json", MAP);
    // The first visible value is X. Code arrives two NBAs after the strobe.
    let mut sv = String::from(
        "`timescale 1ps/1fs
module dut(output reg ready, output reg [31:0] code);
reg [31:0] next_code, stage;
always @(posedge ready) stage <= next_code;
always @(stage) code <= stage;
initial begin ready=0;\n",
    );
    for i in 0..64 {
        let phase = TAU * (i * 15) as f64 / 64.;
        let code = (2e9 + 1e9 * phase.sin() + 1e6 * (3. * phase).sin()).round() as u64;
        writeln!(sv, "next_code=32'd{code}; #2 ready<=1; #2 ready<=0;").unwrap();
    }
    sv.push_str("end\nendmodule");
    b.put("dut.sv", &sv);
    (b, sv)
}

fn result(s: &str, label: &str) -> f64 {
    s.lines()
        .filter_map(|line| line.split_once(" = "))
        .find(|(k, _)| *k == label)
        .unwrap()
        .1
        .parse()
        .unwrap()
}

// Synthetic SKY130 B01 output bus. Exercise the same unsigned d10..d0 and
// rising DV interface as the collector without requiring a PDK installation.
fn sky130_sar(codes: &[u16]) -> Bench {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "SKY130 SAR monitor\nVdd vdd 0 1.8\nRdd vdd 0 1k\n.tran 1p 1024p\n.end",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"captures":{"adc":{"code":"d","strobe":"dv"}}},"report":{"adc_spectrum":{"samples":256,"bin":31}}}"#,
    );
    let mut sv = String::from(
        "`timescale 1ps/1fs\nmodule dut(output reg dv, output reg [10:0] d);\ninitial begin dv=0;\n",
    );
    for code in codes {
        assert!(*code < 2048);
        writeln!(sv, "d=11'd{code}; #2 dv=1; #2 dv=0;").unwrap();
    }
    sv.push_str("end\nendmodule");
    b.put("dut.sv", &sv);
    b
}

#[test]
fn sky130_sar_fft_256_matches_independent_dft() {
    // HD5 folds to 101. Include an unrelated spur and make Nyquist the
    // largest spur so both its weight and the harmonic selection matter.
    let codes: Vec<_> = (0..256)
        .map(|i| {
            let t = TAU * i as f64 / 256.;
            (1024.
                + 920. * (31. * t).sin()
                + 5. * (155. * t).cos()
                + 4. * (7. * t).sin()
                + if i % 2 == 0 { 6. } else { -6. })
            .round() as u16
        })
        .collect();
    // Direct projections of the quantized codes, independent of the CLI FFT.
    let mut power = [0.; 129];
    for (k, p) in power.iter_mut().enumerate().skip(1) {
        let (mut a, mut b) = (0., 0.);
        for (i, &code) in codes.iter().enumerate() {
            let (sin, cos) = (TAU * ((k * i) % 256) as f64 / 256.).sin_cos();
            a += f64::from(code) * cos;
            b += f64::from(code) * sin;
        }
        *p = (a * a + b * b) * if k == 128 { 1. } else { 2. };
    }
    let signal = std::mem::take(&mut power[31]);
    let sndr = 10. * (signal / power.iter().sum::<f64>()).log10();
    let harmonics = power[62] + power[93] + power[124] + power[101];
    let b = sky130_sar(&codes);
    let run = |threads| {
        let out = b.recording(
            "dut.sp",
            "dut",
            threads,
            &["--mode", "event", "--threads", threads],
        );
        [
            ("adc_sinad_db", sndr),
            ("adc_enob", (sndr - 1.76) / 6.02),
            ("adc_sfdr_dbc", 10. * (signal / power[128]).log10()),
            ("adc_thd_dbc", 10. * (harmonics / signal).log10()),
        ]
        .map(|(name, expected)| {
            let actual = result(&out, name);
            assert!(
                (actual - expected).abs() < 1e-9,
                "{name}: {actual} vs {expected}"
            );
            actual.to_bits()
        })
    };
    assert_eq!(run("1"), run("20"));
}

#[test]
fn sky130_sar_fft_rejects_missing_last_conversion() {
    let b = sky130_sar(&[1024; 255]);
    let out = b.cosim_top("dut.sp", "dut", &["--mode", "event"]);
    let error = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && error.contains("collected 255 of 256"),
        "{error}"
    );
    assert!(!String::from_utf8_lossy(&out.stdout).contains("adc_sinad_db"));
}

#[cfg(unix)]
#[test]
fn vpi_postponed_adc_with_no_electrical_ports() {
    let (b, sv) = bench();
    // Require both vector words, including bit 52, after two stages of NBA.
    b.put(
        "dut.sv",
        &sv.replace("[31:0]", "[52:0]")
            .replace("code <= stage;", "code <= (stage << 21) | 1;"),
    );
    b.put(
        "map.json",
        &MAP.replace("\"bin\":15", "\"bin\":15,\"signed\":true"),
    );
    let run = |extra: &[&str]| {
        success(
            b.run(
                &[
                    &["mc", "--analysis", "cosim", "--runs", "2"][..],
                    INPUT,
                    extra,
                ]
                .concat(),
            ),
        )
    };
    let reference = run(&["--sync", "sv"]);
    assert_eq!(reference.matches(",ok,").count(), 2);
    for (backend, bin) in super::vpi::peers() {
        for threads in ["1", "20"] {
            assert_eq!(
                run(&[
                    "--sync",
                    "vpi",
                    "--digital-backend",
                    backend,
                    "--digital-bin",
                    bin.to_str().unwrap(),
                    "--threads",
                    threads,
                ]),
                reference
            );
        }
    }
}

#[test]
fn adc_spectrum_postponed_frames_and_waveformless_mc() {
    let (b, _) = bench();
    let mc = success(
        b.run(
            &[
                &["mc", "--analysis", "cosim", "--runs", "2", "--threads", "2"],
                INPUT,
            ]
            .concat(),
        ),
    );
    assert!(!b.0.join("cosim.zwf").exists() && !b.0.join("cosim.events").exists());
    let mut rows = mc.lines();
    assert_eq!(rows.next().unwrap(), "run,status,adc_enob,adc_sinad_db,adc_sfdr_dbc,adc_thd_dbc,committed_trajectory_hash,event_log_hash");
    let rows: Vec<_> = rows.map(|r| r.split(',').collect::<Vec<_>>()).collect();
    assert_eq!(rows.len(), 2);
    assert_eq!(rows[0][1], "ok");
    assert_eq!(rows[0][1..], rows[1][1..]);
    for (mode, options) in [
        ("event", &[][..]),
        ("event", &["--save-at", "98ps", "--save-state", "cut"][..]),
        ("event", &["--restart", "cut"][..]),
    ] {
        let out = success(
            b.cosim_top(
                "dut.sp",
                "dut",
                &[
                    &[
                        "--mode",
                        mode,
                        "--wave-out",
                        &format!("{mode}{}.zwf", options.len()),
                        "--event-log",
                        &format!("{mode}{}.events", options.len()),
                    ][..],
                    options,
                ]
                .concat(),
            ),
        );
        for (i, (key, expected)) in [
            ("adc_enob", (60. - 1.76) / 6.02),
            ("adc_sinad_db", 60.),
            ("adc_sfdr_dbc", 60.),
            ("adc_thd_dbc", -60.),
        ]
        .into_iter()
        .enumerate()
        {
            let v = result(&out, key);
            assert!((v - expected).abs() < 1e-5, "{key} = {v}");
            assert_eq!(v, rows[0][2 + i].parse::<f64>().unwrap());
        }
    }
}

#[test]
fn adc_spectrum_waits_for_a_known_strobe_before_reset_2110() {
    let (b, sv) = bench();
    let mut peers = vec![("icarus", std::path::PathBuf::from("iverilog"))];
    peers.extend(super::xezim::binary().map(|bin| ("xezim", bin)));
    let run = |backend: &str, bin: &std::path::Path| {
        let out = success(b.cosim_top(
            "dut.sp",
            "dut",
            &[
                "--digital-backend",
                backend,
                "--digital-bin",
                bin.to_str().unwrap(),
                "--no-wave",
            ],
        ));
        ["adc_enob", "adc_sinad_db", "adc_sfdr_dbc", "adc_thd_dbc"].map(|key| result(&out, key))
    };
    let mut reference = None;
    for (backend, bin) in peers {
        b.put("dut.sv", &sv);
        let baseline = run(backend, &bin);
        assert_eq!(*reference.get_or_insert(baseline), baseline, "{backend}");
        // Neither reset may sample the idle X bus, even if a Z precedes the
        // first known high.
        for reset in ["#1 ready=0;", "#1 ready=1'bz; #1 ready=1; #1 ready=0;"] {
            let delayed = sv.replacen("ready=0;", reset, 1);
            assert_ne!(delayed, sv, "missing ready reset in fixture");
            b.put("dut.sv", &delayed);
            assert_eq!(run(backend, &bin), baseline, "{backend}: {reset}");
        }
    }
}

#[test]
fn adc_spectrum_rejects_unknowns_and_bad_apertures() {
    let (b, sv) = bench();
    let mut peers = vec![("icarus", std::path::PathBuf::from("iverilog"))];
    peers.extend(super::xezim::binary().map(|bin| ("xezim", bin)));
    for (map, source, error) in [
        (
            MAP.replace(":64", ":4").replace(":15", ":1"),
            sv.clone(),
            "8..=1048576",
        ),
        (MAP.replace(":64", ":63"), sv.clone(), "power of two"),
        (MAP.replace(":15", ":32"), sv.clone(), "below Nyquist"),
        (MAP.replace(":15", ":16"), sv.clone(), "bin must be odd"),
        (
            MAP.replace(
                "\"bin\":15",
                "\"bin\":3,\"osr\":2,\"window\":\"rectangular\"",
            ),
            sv.clone(),
            "requires a Hann window",
        ),
        (
            MAP.replace("\"bin\":15", "\"bin\":9,\"osr\":4"),
            sv.clone(),
            "mainlobe",
        ),
        (
            MAP.replace("\"bin\":15", "\"bin\":15,\"signed\":1"),
            sv.clone(),
            "boolean",
        ),
        (
            MAP.replace(":64", ":128"),
            sv.clone(),
            "collected 64 of 128",
        ),
        (
            MAP.into(),
            "module dut(output reg ready, output reg [31:0] code); endmodule".into(),
            "collected 0 of 64 samples",
        ),
        (
            MAP.into(),
            sv.replacen("ready<=1", "ready<=1'bx", 1),
            "ADC strobe",
        ),
        (
            MAP.into(),
            sv.replacen("ready<=1", "ready<=1'bz", 1),
            "ADC strobe",
        ),
        (
            MAP.into(),
            sv.replacen("#2 ready<=1", "next_code=32'bx; #2 ready<=1", 1),
            "invalid ADC code",
        ),
        (
            MAP.into(),
            sv.replacen("#2 ready<=1", "next_code=32'b10z1; #2 ready<=1", 1),
            "invalid ADC code",
        ),
        (
            MAP.into(),
            // Two consecutive long periods followed by 4 ps periods
            // cannot be explained by rounding a single clock.
            sv.replacen("#2 ready<=0", "#3 ready<=0", 2),
            "nonuniform ADC strobe",
        ),
    ] {
        b.put("map.json", &map);
        b.put("dut.sv", &source);
        for (backend, bin) in &peers {
            let out = b.cosim_top(
                "dut.sp",
                "dut",
                &[
                    "--digital-backend",
                    backend,
                    "--digital-bin",
                    bin.to_str().unwrap(),
                ],
            );
            assert!(!out.status.success(), "{backend} accepted {error}");
            let stderr = String::from_utf8_lossy(&out.stderr);
            assert!(stderr.contains(error), "{backend}: {stderr}");
            assert_eq!(
                b.0.join("cosim.zwf").exists(),
                b.0.join("cosim.events").exists()
            );
            if b.0.join("cosim.zwf").exists() {
                assert_eq!(out.status.code(), Some(4));
                assert!(b.wave("cosim.zwf").rows() > 0);
                for path in ["cosim.zwf", "cosim.events"] {
                    std::fs::remove_file(b.0.join(path)).unwrap();
                }
            }
        }
    }
}

#[test]
fn hann_idle_pattern_has_no_in_band_conversion_metrics() {
    let (b, _) = bench();
    b.put(
        "map.json",
        &MAP.replace("\"bin\":15", "\"bin\":3,\"osr\":2,\"harmonics\":2"),
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module dut(output reg ready=0, output reg code=0);
initial repeat (64) begin code=~code; #2 ready=1; #2 ready=0; end
endmodule",
    );
    let run = |threads| {
        let args = [
            "mc",
            "--analysis",
            "cosim",
            "--runs",
            "2",
            "--threads",
            threads,
        ];
        super::expect_code(b.run(&[&args[..], INPUT].concat()), 5)
    };
    let csv = run("1");
    assert_eq!(csv.matches(",unresolved,,,,,").count(), 2, "{csv}");
    assert_eq!(run("20"), csv);
}

#[test]
fn adc_spectrum_failed_mc_row_preserves_schema() {
    let (b, sv) = bench();
    b.put(
        "dut.sv",
        &sv.replacen("#2 ready<=1", "next_code=32'b10x1; #2 ready<=1", 1),
    );
    let out = b.run(&[&["mc", "--analysis", "cosim", "--runs", "1"], INPUT].concat());
    assert!(String::from_utf8_lossy(&out.stderr).contains("invalid ADC code at tick 2"));
    assert_eq!(success(out).lines().nth(1), Some("0,failed,,,,,,"));
}

#[test]
fn sampled_adc_is_rejected_before_compilation() {
    let (b, _) = bench();
    let out = b.cosim_top(
        "dut.sp",
        "dut",
        &["--mode", "sampled", "--digital-bin", "./absent"],
    );
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("adc_spectrum requires --mode event"));
}

#[test]
fn restore_verifies_raw_drive_before_validating_adc_fields() {
    let (b, sv) = bench();
    success(b.cosim_top(
        "dut.sp",
        "dut",
        &["--save-at", "98ps", "--save-state", "cut"],
    ));
    b.put("dut.sv", &sv.replacen("ready<=1", "ready<=1'bx", 1));
    let out = b.cosim_top(
        "dut.sp",
        "dut",
        &[
            "--restart",
            "cut",
            "--wave-out",
            "replay.zwf",
            "--event-log",
            "replay.events",
        ],
    );
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success());
    assert!(
        err.contains("COSIM-RESTORE-DIVERGED") && err.contains("project_sha256"),
        "{err}"
    );
}

#[test]
fn generated_adc_columns_cannot_shadow_measures() {
    let (b, _) = bench();
    b.put(
        "dut.sp",
        "ADC measure collision
Vdd vdd 0 1
.tran 1p 8p
.meas tran adc_enob max v(vdd)",
    );
    for opts in [
        &["cosim"][..],
        &["mc", "--analysis", "cosim", "--runs", "2"][..],
        &["cosim", "--sweep"],
    ] {
        let out = b.run(&[opts, INPUT].concat());
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&out.stderr)
                .contains("duplicate cosim output column \"adc_enob\""),
            "{out:?}"
        );
    }
}

#[test]
fn signed_quantizer_and_second_order_delta_sigma_sqnr() {
    const N: usize = 2048;
    const BIN: usize = 7;
    let b = Bench::new();
    let mut peers = vec![("icarus", std::path::PathBuf::from("iverilog"))];
    peers.extend(super::xezim::binary().map(|bin| ("xezim", bin)));
    b.put(
        "dut.sp",
        &format!("ADC\nVdd vdd 0 1\nRdd vdd 0 1k\n.tran 1p {}p", 4 * N),
    );
    b.put(
        "dut.sv",
        &format!(
            "`timescale 1ps/1fs
module dut(output reg ready=0, output reg signed [15:0] code);
reg [15:0] rom[0:{}]; integer i;
initial begin
  $readmemh(\"{}\", rom);
  for (i=0; i<{}; i=i+1) begin code=rom[i]; #2 ready=1; #2 ready=0; end
end endmodule",
            N - 1,
            b.0.join("codes.hex").to_string_lossy().replace('\\', "/"),
            N
        ),
    );
    let mut last_sqnr = 0.;
    for osr in [1, 16, 32] {
        let (mut e1, mut e2) = (0., 0.);
        let mut rom = String::new();
        let codes: Vec<_> = (0..N)
            .map(|i| {
                let sine = (TAU * ((i * BIN) % N) as f64 / N as f64 + 0.21).sin();
                let code = if osr == 1 {
                    (32767. * sine).round() as i16
                } else {
                    // One-bit quantizer with error feedback NTF (1-z^-1)^2.
                    let input = 0.45 * sine - 2. * e1 + e2;
                    let bit = if input >= 0. { 1 } else { -1 };
                    (e2, e1) = (e1, f64::from(bit) - input);
                    bit
                };
                writeln!(rom, "{:04x}", code as u16).unwrap();
                f64::from(code)
            })
            .collect();
        b.put("codes.hex", &rom);
        b.put(
            "map.json",
            &format!(
                r#"{{"schema_version":3,"structure":{{"captures":{{"adc":{{
            "code":"code","strobe":"ready"}}}}}},"report":{{"adc_spectrum":{{"samples":{N},"bin":{BIN},"signed":true,"osr":{osr}}}}}}}"#
            ),
        );

        // Independent direct DFT over the physical signal band.
        let mean = codes.iter().sum::<f64>() / N as f64;
        let windowed: Vec<_> = codes
            .iter()
            .enumerate()
            .map(|(i, x)| {
                let w = if osr == 1 {
                    1.
                } else {
                    0.5 - 0.5 * (TAU * i as f64 / N as f64).cos()
                };
                (x - mean) * w
            })
            .collect();
        let (mut signal, mut noise) = (0., 0.);
        for k in 1..=N / 2 / osr {
            let (mut re, mut im) = (0., 0.);
            for (i, &x) in windowed.iter().enumerate() {
                let (s, c) = (TAU * ((k * i) % N) as f64 / N as f64).sin_cos();
                re += c * x;
                im += s * x;
            }
            let power = (re * re + im * im) * if k == N / 2 { 1. } else { 2. };
            if k.abs_diff(BIN) <= usize::from(osr > 1) {
                signal += power;
            } else {
                noise += power;
            }
        }
        let expected = 10. * (signal / noise).log10();
        match osr {
            1 => assert!((expected - (6.02 * 16. + 1.76)).abs() < 0.6),
            16 => assert!((35. ..45.).contains(&expected)),
            _ => assert!((expected - last_sqnr - 15.).abs() < 3.),
        }
        last_sqnr = expected;
        let mut baseline = None;
        for (backend, bin) in &peers {
            for threads in ["1", "20"] {
                let output = success(b.cosim_top(
                    "dut.sp",
                    "dut",
                    &[
                        "--threads",
                        threads,
                        "--digital-backend",
                        backend,
                        "--digital-bin",
                        bin.to_str().unwrap(),
                        "--wave-out",
                        &format!("{backend}-{threads}-{osr}.zwf"),
                        "--event-log",
                        &format!("{backend}-{threads}-{osr}.events"),
                    ],
                ));
                let sqnr = result(&output, "adc_sinad_db");
                assert!(
                    (sqnr - expected).abs() < 1e-6,
                    "{backend} {threads}T OSR {osr}: {sqnr} vs {expected}"
                );
                assert_eq!(*baseline.get_or_insert(sqnr), sqnr);
                eprintln!("{backend} {threads}T OSR {osr}: {sqnr:.5} dB");
            }
        }
    }
}

#[test]
fn adc_fom_rejects_nonuniform_incomplete_aperture() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "ADC FoM\nVs rail 0 1\nRload rail 0 1k\n.tran 1p 26p\n.end",
    );
    b.put(
        "map.json",
        &MAP.replace(
            r#""captures""#,
            r#""power_rails":[{"name":"core","node":"rail","branch":"Vs"}],"captures""#,
        )
        .replace(":64", ":32"),
    );
    let mut sv = String::from(
        "`timescale 1ps/1fs\nmodule dut(output reg ready, output reg [7:0] code);
         initial begin ready=0; code=1;\n",
    );
    let mut tick = 0;
    for edge in [1, 4, 7, 10, 13, 17, 21, 25] {
        writeln!(sv, "#{} ready=1; #1 ready=0;", edge - tick).unwrap();
        tick = edge + 1;
    }
    sv.push_str("end\nendmodule");
    b.put("dut.sv", &sv);
    let out = b.cosim_top("dut.sp", "dut", &["--no-wave"]);
    assert!(!out.status.success());
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("nonuniform ADC strobe at tick 25"), "{err}");
}

#[test]
fn adc_fom_exact_aperture_including_last_period() {
    let (b, _) = bench();
    let deck = "ADC FoM
Vdd vdd 0 1
Vs rail 0 PWL(0 10 1p 10 1.5p 2 258p 2 259p 10)
Rload rail 0 1k
.tran 1p 260p 0 0.1p";
    b.put("dut.sp", deck);
    for osr in [1, 2] {
        b.put(
            "map.json",
            &MAP.replace(
                r#""captures""#,
                r#""power_rails":[{"name":"core","node":"rail","branch":"Vs"}],"captures""#,
            )
            .replace(
                r#""bin":15"#,
                &format!(r#""bin":15,"harmonics":2,"osr":{osr}"#),
            ),
        );
        let mut baseline = None;
        for (id, threads, opts) in [
            ("cold", "1", &[][..]),
            (
                "save",
                "20",
                &["--save-at", "98ps", "--save-state", &format!("{osr}.cut")][..],
            ),
            ("resume", "20", &["--restart", &format!("{osr}.cut")][..]),
        ] {
            let args = [&["--threads", threads][..], opts].concat();
            let report = b.recording("dut.sp", "dut", &format!("{osr}{id}"), &args);
            let enob = result(&report, "adc_enob");
            let sinad = result(&report, "adc_sinad_db");
            let fom = [
                "adc_fom_walden_j",
                "adc_fom_walden_2bw_j",
                "adc_fom_schreier_db",
            ]
            .map(|k| result(&report, k));
            let energy = 4e-3 * 64. * 4e-12;
            assert!((fom[0] * enob.exp2() * 64. / energy - 1.).abs() < 1e-10);
            assert_eq!(fom[1], fom[0] * osr as f64);
            assert!(
                (fom[2] - sinad - 10. * (64. / (2. * osr as f64 * energy)).log10()).abs() < 1e-10
            );
            assert_eq!(*baseline.get_or_insert(fom), fom);
        }
    }
    b.put("dut.sp", &deck.replace("260p", "258p"));
    let exact = b.recording("dut.sp", "dut", "exact", &[]);
    assert!(result(&exact, "adc_fom_walden_j") > 0.);
    b.put("dut.sp", &deck.replace("260p", "128p"));
    let partial = b.recording("dut.sp", "dut", "partial", &[]);
    assert!(partial.contains("adc_fom_walden_j = unresolved"));
    assert!(partial.contains("adc_enob = unresolved"));
    b.put("dut.sp", &deck.replace("260p", "257p"));
    let report = success(b.cosim_top("dut.sp", "dut", &[]));
    assert_eq!(
        report
            .lines()
            .filter(|s| s.starts_with("adc_fom_") && s.ends_with(" = unresolved"))
            .count(),
        3
    );
    assert!(result(&report, "adc_enob").is_finite());
}
