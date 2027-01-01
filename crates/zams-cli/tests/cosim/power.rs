use super::{success, Bench};
use std::collections::BTreeMap;

#[test]
fn power_only_map_reports_differential_supply_power() {
    let b = Bench::new();
    b.put("dut.sv", "module sar; endmodule");
    b.put(
        "dut.sp",
        "supply only\nVref ref 0 1\nVs rail ref 2\nRload rail ref 1k\n.tran 1p 8p",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"power_rails":[{"name":"load","node":"rail","ref_node":"ref","branch":"Vs"}]}}"#,
    );
    let report = success(b.cosim("dut.sp", &[]));
    let power = report
        .lines()
        .find_map(|s| s.strip_prefix("rail_load_avg_power_w = "))
        .unwrap();
    assert!((power.parse::<f64>().unwrap() - 4e-3).abs() < 1e-14);
}

#[test]
fn spectre_supply_aliases_only_rename_rail_branches() {
    for decoy in ["", "other (v__supply 0) vsource dc=5"] {
        let b = Bench::new();
        b.put("dut.sv", "module sar; endmodule");
        b.put(
            "dut.scs",
            &format!(
                "simulator lang=spectre
reference (reference 0) vsource dc=1 mag=1
supply (supply reference) vsource dc=1 mag=1
load (supply reference) resistor r=1k
{decoy}
zero (v__reference 0) vsource dc=0
run tran step=1p stop=8p"
            ),
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"power_rails":[{"name":"load","node":"supply","ref_node":"reference","branch":"supply"}]}}"#,
        );
        let report = success(b.cosim("dut.scs", &[]));
        let energy: f64 = report
            .lines()
            .find_map(|s| s.strip_prefix("rail_load_energy_j = "))
            .unwrap()
            .parse()
            .unwrap();
        assert!((energy / 8e-15 - 1.).abs() < 1e-10, "{report}");
    }
}

#[test]
fn committed_supply_energy_charge_and_power() {
    for reference in ["0", "PWL(0 2 32p 3 64p 2)"] {
        let b = Bench::new();
        b.put(
            "dut.sp",
            &format!(
                "delivered energy
Vdd vdd 0 1
Vref ref 0 {reference}
Vs rail ref 2
Rload rail ref 1k
Vr in ref PWL(0 0 2p 0 22p 2 64p 2)
Rcharge in cap 10
Cstore cap ref 100f
Rpad pad 0 1k
.option reltol=1e-6
.tran 1p 64p 0 0.1p
.meas tran window integ p(rail, ref, Vs) from=5.25p to=47.75p
.meas tran watts avg p(rail,ref,Vs)
.meas tran stored integ p(cap,ref,Vr)
.meas tran ground_work integ p(rail,Vs)
.end"
            ),
        );
        b.put(
            "dut.sv",
            "`timescale 1ps/1fs
module sar(output reg drive=0); initial begin #13 drive=1; #18 drive=0; end endmodule",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{
            "power_rails":[{"name":"load","node":"rail","ref_node":"ref","branch":"Vs"}],"ports":{"d2a":[{"port":"drive","node":"pad"}]}}}"#,
        );
        let args = [
            "--netlist",
            "dut.sp",
            "--connect",
            "map.json",
            "--sv",
            "dut.sv",
            "--top",
            "sar",
        ];
        let sweep = success(b.run(&[&["cosim", "--sweep"][..], &args].concat()));
        let mc =
            success(b.run(&[&["mc", "--analysis", "cosim", "--runs", "2"][..], &args].concat()));
        assert!(!b.0.join("cosim.zwf").exists() && !b.0.join("cosim.events").exists());
        let report = success(b.cosim("dut.sp", &["--save-at", "13ps", "--save-state", "cut"]));
        let restored = success(b.cosim(
            "dut.sp",
            &[
                "--restart",
                "cut",
                "--wave-out",
                "restored.zwf",
                "--event-log",
                "restored.events",
            ],
        ));
        let scalars: BTreeMap<_, _> = report.lines().filter_map(|s| s.split_once(" = ")).collect();
        assert_eq!(
            scalars,
            restored
                .lines()
                .filter_map(|s| s.split_once(" = "))
                .collect()
        );
        let rollbacks: u64 = report
            .lines()
            .find_map(|s| s.strip_prefix("rollback_count="))
            .unwrap()
            .parse()
            .unwrap();
        assert!(rollbacks > 0);
        let expected = [
            ("window", 4e-3 * 42.5e-12),
            ("watts", 4e-3),
            ("stored", 0.5 * 100e-15 * 4.),
            (
                "ground_work",
                (if reference == "0" { 2. } else { 4.5 }) * 2e-3 * 64e-12,
            ),
            ("rail_load_energy_j", 4e-3 * 64e-12),
            ("rail_load_charge_c", 2e-3 * 64e-12),
            ("rail_load_avg_power_w", 4e-3),
        ];
        for (key, expected) in expected {
            let v: f64 = scalars[key].parse().unwrap();
            let tol = if key == "stored" { 2e-4 } else { 1e-10 };
            assert!(
                (v / expected - 1.).abs() < tol,
                "{reference} {key}: {v} vs {expected}"
            );
            for table in [&sweep, &mc] {
                let mut lines = table.lines();
                let col = lines
                    .next()
                    .unwrap()
                    .split(',')
                    .position(|s| s == key)
                    .unwrap();
                for line in lines {
                    assert_eq!(line.split(',').nth(col).unwrap().parse::<f64>().unwrap(), v);
                }
            }
        }
    }
}

#[test]
fn power_only_voltage_traces_match_offline_exports() {
    let b = Bench::new();
    b.put("dut.sv", "module sar; endmodule");
    b.put(
        "dut.sp",
        "supply\nVdd vdd 0 1\nRload vdd 0 100\n.tran 1p 8p\n.end",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"power_rails":[{"name":"load","node":"vdd","branch":"Vdd"}]},"observe":{"probes":["vdd"]}}"#,
    );
    let pulse = b.cosim("dut.sp", &["--min-pulse-ps", "1"]);
    assert!(
        !pulse.status.success() && String::from_utf8_lossy(&pulse.stderr).contains("boundary pins")
    );
    for threads in ["1", "20"] {
        let vcd = format!("{threads}.vcd");
        let fst = format!("{threads}.fst");
        let report = b.recording(
            "dut.sp",
            "sar",
            threads,
            &[
                "--threads",
                threads,
                "--wave-grid",
                "uniform",
                "--vcd-out",
                &vcd,
                "--fst-out",
                &fst,
            ],
        );
        let watts = report
            .lines()
            .find_map(|s| s.strip_prefix("rail_load_avg_power_w = "))
            .unwrap();
        assert!((watts.parse::<f64>().unwrap() - 0.01).abs() < 1e-14);
        let wave = format!("{threads}.zwf");
        let log = format!("{threads}.events");
        assert!(b.bytes(&log).is_empty());
        assert_eq!(super::column(&mut b.wave(&wave), "v(vdd)"), vec![1.; 9]);
        assert!(b.bytes(&vcd).ends_with(b"#0\nr1e0 s1\n#8000\n"));
        for format in ["vcd", "fst"] {
            let offline = format!("offline-{threads}.{format}");
            success(b.run(&[
                "wave", "export", &wave, "--format", format, "--events", &log, "--out", &offline,
            ]));
            assert_eq!(b.bytes(&offline), b.bytes(&format!("{threads}.{format}")));
            assert_eq!(b.bytes(&offline), b.bytes(&format!("1.{format}")));
        }
    }
}

#[test]
fn issue_1431_two_ac_snapshots_keep_the_settled_capacitor_current_quiet() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1ps\nmodule sar(output reg q); initial begin q=0; #1000 q=1; end endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    for controlled in [true, false] {
        let extra = if controlled {
            "H1 h 0 Vb 1k\nRh h 0 1k\n.meas tran ipk max i(Vb) from=250n to=380n\n.meas tran irms rms i(Vb) from=250n to=380n"
        } else {
            ""
        };
        b.put(
            "dut.sp",
            &format!(
                "Settled RC
Vb b 0 0.5 AC 1
Vdd vdd 0 1
R1 q out 1k
C1 out 0 1p
Cb b out 0.1p
{extra}
.tran 10p 400n
.ac dec 1 1meg 1g
.end"
            ),
        );
        let args = if controlled {
            &["--max-step", "1n", "--probe", "v(h)"][..]
        } else {
            &["--probe", "v(out)"][..]
        };
        let out = b.compare_recordings(
            &["dut.sv", "--digital-backend", "icarus"],
            &[args, &["--actimes", "100n,200n"]].concat(),
            &["4", "8"],
        );
        if controlled {
            for name in ["ipk", "irms"] {
                assert!(super::boundary::scalar(&out, name).abs() < 1e-12, "{out}");
            }
        }
    }
}
