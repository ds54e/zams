use super::{column, json, success, Bench};

#[test]
fn issue_2115_real_ports_use_decimal_values_in_csv_and_json() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "DAC\nVsense in 0 0.7\nRy y 0 1meg\n.tran 10p 5n\n.end",
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1ps
module sar(output real vctl, input real sense);
  real copy; assign copy = vctl;
  initial begin vctl = 2.0; #1000 vctl = 2.5; #1000 vctl = 3.0; #1000 vctl = 2.75; end
endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
        "a2d_real":[{"port":"sense","node":"in"}],
        "d2a_real":[{"port":"vctl","node":"y","r_ohm":1}]}},
        "observe":{"rtl":[{"name":"copy","path":"copy"}]}}"#,
    );
    b.deterministic_recording(&["--observe-out", "rtl.observe", "--probe", "r(vctl)"]);
    let doc = json::parse(&success(b.run(&[
        "wave",
        "query",
        "--events",
        "cosim.events",
        "--observe",
        "rtl.observe",
        "--json",
        "-o",
        "levels.csv",
    ])));
    let rows = doc["runs"].array()[0]["table"]["rows"].array();
    let csv = String::from_utf8(b.bytes("levels.csv")).unwrap();
    let expected = [
        ("a2d_real,sense", "", "0.7"),
        ("d2a_real,vctl", "", "2"),
        ("observe,copy", "", "2"),
        ("d2a_real,vctl", "2", "2.5"),
        ("observe,copy", "2", "2.5"),
        ("d2a_real,vctl", "2.5", "3"),
        ("observe,copy", "2.5", "3"),
        ("d2a_real,vctl", "3", "2.75"),
        ("observe,copy", "3", "2.75"),
    ];
    assert_eq!(rows.len(), expected.len());
    assert_eq!(csv.lines().count(), expected.len() + 1);
    for ((signal, old, new), (row, line)) in expected
        .into_iter()
        .zip(rows.iter().zip(csv.lines().skip(1)))
    {
        assert_eq!(
            line.split_once(',').unwrap().1,
            format!("{signal},{old},{new}")
        );
        let fields = row.array();
        if old.is_empty() {
            assert!(matches!(fields[3], json::Json::Null));
        } else {
            assert_eq!(fields[3].string(), old);
        }
        assert_eq!(fields[4].string(), new);
    }
}

#[test]
fn observe_split_real_output_preserves_fractional_value_2112() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "Gain\nVin x 0 0.7\nRq q 0 1k\n.tran 1p 10p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
        "a2d_real":[{"port":"x","node":"x"}],
        "d2a_real":[{"port":"y","node":"q","r_ohm":1000}]}},
        "observe":{"rtl":[{"name":"vctl","path":"u.vctl"}]}}"#,
    );
    for decl in [
        "output vctl; real vctl;",
        "real vctl; output vctl;",
        "output real vctl;",
    ] {
        b.put(
            "dut.sv",
            &format!(
                "module sar(input real x, output real y);
            lf u(.vin(x), .vctl(y)); endmodule
            module lf(vin, vctl); input real vin; {decl}
            always @(vin) vctl = 3.0 * vin; endmodule"
            ),
        );
        b.recording(
            "dut.sp",
            "sar",
            "gain",
            &[
                "--digital-backend",
                "icarus",
                "--observe-out",
                "gain.observe",
            ],
        );
        let expected = (3.0 * 0.7_f64).to_bits();
        assert_eq!(
            b.bytes("gain.observe"),
            format!("#zams.observe/1\n0\tvctl\tr{expected:016x}\n").as_bytes(),
            "{decl}"
        );
    }
}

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
                        "--digital-backend",
                        backend,
                        "--digital-bin",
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
                let mut wave = b.wave(&format!("{id}.zwf"));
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
fn xezim_delivers_the_first_real_word_once_even_at_zero_volts() {
    let Some(bin) = super::xezim::binary() else {
        return;
    };
    for sensitivity in ["@(vin)", "@*"] {
        for voltage in [0.0_f64, 0.001] {
            let b = Bench::new();
            b.put(
                "dut.sp",
                &format!("gain\nVin in 0 {voltage}\nRl out 0 1k\n.tran 1p 10p\n.end\n"),
            );
            b.put(
                "map.json",
                r#"{"schema_version":3,"structure":{"sample_ps":1,"ports":{
                    "a2d_real":[{"port":"vin","node":"in","delta_abs":0.1}],
                    "d2a_real":[{"port":"vout","node":"out","r_ohm":1}]}}}"#,
            );
            b.put(
                "dut.sv",
                &format!(
                    r#"module sar(input real vin, output real vout);
                    always {sensitivity} begin
                        $display("sample %016h", $realtobits(vin));
                        vout = 1.0 - vin;
                    end
                endmodule"#
                ),
            );
            for mode in ["event", "sampled"] {
                for sync in ["sv", "vpi"] {
                    if sync == "vpi" && !cfg!(unix) {
                        continue;
                    }
                    let name = format!("{mode}-{sync}");
                    let common = ["--mode", mode, "--sync", sync];
                    let ic = ["--digital-backend", "icarus"];
                    b.recording("dut.sp", "sar", "reference", &[&common[..], &ic].concat());
                    let xe = [
                        "--digital-backend",
                        "xezim",
                        "--digital-bin",
                        bin.to_str().unwrap(),
                    ];
                    let text = b.compare_recordings(
                        &["dut.sv"],
                        &[&common[..], &xe].concat(),
                        &["4", "8"],
                    );
                    let samples: Vec<_> =
                        text.lines().filter(|s| s.starts_with("sample ")).collect();
                    assert_eq!(
                        samples,
                        [format!("sample {:016x}", voltage.to_bits())],
                        "{name} {sensitivity}"
                    );
                    let mut wave = b.wave("cosim.zwf");
                    assert_eq!(
                        column(&mut wave, "r(vout)")[0].to_bits(),
                        (1.0 - voltage).to_bits()
                    );
                    b.recording(
                        "dut.sp",
                        "sar",
                        "saved",
                        &[
                            &common[..],
                            &xe,
                            &["--save-at", "0ps", "--save-state", &name],
                        ]
                        .concat(),
                    );
                    let restore = ["--restart", &name];
                    b.recording(
                        "dut.sp",
                        "sar",
                        "restored",
                        &[&common[..], &xe, &restore].concat(),
                    );
                    for ext in ["events", "zwf"] {
                        let reference = b.bytes(&format!("reference.{ext}"));
                        for stem in ["cosim", "restored"] {
                            assert_eq!(
                                b.bytes(&format!("{stem}.{ext}")),
                                reference,
                                "{name} {stem}"
                            );
                        }
                    }
                }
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

#[test]
fn issue_1372_releasing_a_norton_ramp_resolves_a_resistive_pad() {
    use super::boundary::scalar;

    let b = Bench::new();
    b.put(
        "dut.sp",
        "Resistive pad
Vdd vdd 0 1
Rh hq 0 1k
R1 pad 0 20k
.meas tran tf when v(pad)=0.5 fall=1
.meas tran v1003 find v(pad) at=1003p
.tran 10p 1.2n
.end",
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(output real g, output real j, input wire s, output logic q);
  initial begin g=0.02; j=0.02; q=0; #5 g=0; j=0; #998 q=s; end
endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
        "d2a_real":[{"g_port":"g","j_port":"j","node":"pad","tr_ps":1000,"dc_g":0.02,"dc_j":0.02}],
        "d2a":[{"port":"q","node":"hq"}],"a2d":[{"port":"s","node":"pad"}]}}}"#,
    );
    let out = b.compare_recordings(
        &["dut.sv", "--digital-backend", "icarus"],
        &["--probe", "d(q)"],
        &["4", "8"],
    );
    // With s ps left on the ramp, V = 20s/(20s + 50). The receiver
    // stays high until the pad reaches 1/3 V at 1003.75 ps.
    assert!((scalar(&out, "tf") * 1e12 - 1002.5).abs() < 0.01, "{out}");
    assert!((scalar(&out, "v1003") - 4. / 9.).abs() < 1e-3, "{out}");
    assert_eq!(scalar(&out, "d(q)"), 1.);
}
