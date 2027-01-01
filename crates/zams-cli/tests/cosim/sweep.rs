use super::{success, xezim, Bench};
use std::{fs, os::unix::fs::PermissionsExt};

const MAP: &str = r#"{"schema_version":3,"structure":{"islands":{"dac":"dac.sp","pvt":"pvt.scs"},"ports":{
    "a2d_real":[{"port":"sense","node":"pvt.out"}],
    "d2a_real":[{"port":"drive","node":"dac.p","return":"n","r_ohm":100}]}}}"#;

const FLAGS: &[&str] = &[
    "cosim",
    "--sv",
    "dut.sv",
    "--top",
    "dut",
    "--connect",
    "map.json",
    "--probe",
    "v(dac.p),v(pvt.out),r(drive)",
];

fn bench() -> Bench {
    let b = Bench::new();
    b.put("dac.sp", "Differential load\n.step param load list 100 300\nRload p n {load}\nVcm n 0 0.25\n.meas tran vmax max v(p)");
    b.put(
        "pvt.scs",
        "simulator lang=spectre
parameters bias=0.5 duration=1n
Vbias (out 0) vsource dc=bias
corners paramset {
bias temp duration
0.5 80 0.5n
1.5 -20 1.5n
}
sw sweep paramset=corners {
t tran step=0.25n stop=duration
}",
    );
    b.put("map.json", MAP);
    b.put(
        "dut.sv",
        "`timescale 1ns/1fs
module dut(input [63:0] sense, output [63:0] drive);
reg late=0;
initial #1 late=1;
assign drive = $realtobits(late ? 2.0 : 1.0);
endmodule",
    );
    b
}

#[test]
fn step_times_paramset_matches_standalone_and_compiles_sv_once() {
    let mut peers = vec![("icarus", "iverilog".into())];
    peers.extend(xezim::binary().map(|p| ("xezim", p)));
    for (backend, bin) in peers {
        let b = bench();
        let compiler = b.0.join("compiler");
        let script = if backend == "icarus" {
            "echo build >> builds\nexec iverilog \"$@\"".to_owned()
        } else {
            std::os::unix::fs::symlink(bin, b.0.join("xezim")).unwrap();
            // The RTL probe runs in its own scratch directory.
            r#"if [ "$1" = --compile ]; then echo build >> builds; fi
exec "$(dirname "$0")/xezim" "$@""#
                .into()
        };
        b.put("compiler", &format!("#!/bin/sh\nset -eu\n{script}\n"));
        fs::set_permissions(&compiler, fs::Permissions::from_mode(0o755)).unwrap();
        for mode in ["event", "sampled"] {
            let args = [
                FLAGS,
                &[
                    "--mode",
                    mode,
                    "--digital-backend",
                    backend,
                    "--digital-bin",
                    "./compiler",
                ],
            ]
            .concat();
            b.put("builds", "");
            let csv = success(b.run(&[&args[..], &["--sweep"]].concat()));
            assert_eq!(b.bytes("builds"), b"build\n");
            let mut rows = csv.lines();
            assert_eq!(rows.next().unwrap(), "dac.load,pvt.corners,pvt.bias,pvt.temp,pvt.duration,point,v(dac.p),v(pvt.out),r(drive),dac.vmax,committed_trajectory_hash,event_log_hash");
            for point in 0..4 {
                let fields: Vec<_> = rows.next().unwrap().split(',').collect();
                let (corner, load) = (point / 2, [100., 300.][point % 2]);
                let (bias, temp, duration, drive) =
                    [(0.5, 80., 0.5e-9, 1.), (1.5, -20., 1.5e-9, 2.)][corner];
                for (&value, expected) in fields[..9].iter().zip([
                    load,
                    corner as f64,
                    bias,
                    temp,
                    duration,
                    point as f64,
                    0.25 + drive * load / (100. + load),
                    bias,
                    drive,
                ]) {
                    assert!(
                        (value.parse::<f64>().unwrap() - expected).abs() < 1e-12,
                        "{fields:?}"
                    );
                }
                // Compare probes, streaming measurement and both hashes against the
                // same corner as a fresh single-point cosim with the same island names.
                b.put(
                    "fixed.json",
                    &MAP.replace("dac.sp", "fixed.sp")
                        .replace("pvt.scs", "fixed.scs"),
                );
                b.put("fixed.sp", &format!("Differential load\nRload p n {load}\nVcm n 0 0.25\n.meas tran vmax max v(p)"));
                b.put("fixed.scs", &format!("simulator lang=spectre\nVbias (out 0) vsource dc={bias}\nopts options temp={temp}\nt tran step=0.25n stop={duration:e}"));
                let mut single = args.clone();
                let map_index = single.iter().position(|s| *s == "map.json").unwrap();
                single[map_index] = "fixed.json";
                let tag = format!("{mode}-{point}");
                let cold = success(
                    b.run(
                        &[
                            &single[..],
                            &[
                                "--wave-out",
                                &format!("{tag}.zwf"),
                                "--event-log",
                                &format!("{tag}.events"),
                            ],
                        ]
                        .concat(),
                    ),
                );
                for (label, &field) in [
                    "v(dac.p)",
                    "v(pvt.out)",
                    "r(drive)",
                    "dac.vmax",
                    "committed_trajectory_hash",
                    "event_log_hash",
                ]
                .into_iter()
                .zip(&fields[6..])
                {
                    let v = cold
                        .lines()
                        .filter_map(|s| s.split_once('='))
                        .find(|(k, _)| k.trim() == label)
                        .unwrap()
                        .1
                        .trim();
                    if label.ends_with("_hash") {
                        assert_eq!(v, field);
                    } else {
                        assert_eq!(
                            v.parse::<f64>().unwrap().to_bits(),
                            field.parse::<f64>().unwrap().to_bits()
                        );
                    }
                }
            }
            assert_eq!(rows.next(), None);
            assert!(!b.0.join("cosim.zwf").exists() && !b.0.join("cosim.events").exists());
        }
    }
}

#[test]
fn scalar_only_options_and_overflow_fail_before_compilation() {
    let b = bench();
    for flags in [
        &["--wave-out", "file"][..],
        &["--event-log", "file"],
        &["--save-at", "2ps", "--save-state", "file"],
        &["--restart", "file"],
        &["--vcd-out", "file"],
        &["--fst-out", "file"],
        &["--format", "bad"],
    ] {
        let result = b.run(&[FLAGS, &["--sweep"], flags].concat());
        assert!(
            !result.status.success() && result.stdout.is_empty(),
            "{result:?}"
        );
        assert!(!b.0.join("file").exists());
    }
    let ordinary = b.run(FLAGS);
    assert!(String::from_utf8_lossy(&ordinary.stderr).contains("--sweep"));
    let json = success(b.run(&[FLAGS, &["--sweep", "--json"]].concat()));
    assert!(json.starts_with(r#"{"schema":"zams.result/3""#));
    assert!(json.contains(r#""columns":[{"name":"dac.load","unit":null},{"name":"pvt.corners""#));
    assert!(json.contains(r#"],"rows":[[100,0,0.5,80,"#));
    let islands = (0..usize::BITS)
        .map(|i| format!(r#""i{i}":"dac.sp""#))
        .collect::<Vec<_>>()
        .join(",");
    b.put(
        "map.json",
        &format!(r#"{{"schema_version":3,"structure":{{"islands":{{{islands}}},"ports":{{"a2d_real":[{{"node":"i0.p","port":"sense"}}]}}}}}}"#),
    );
    let overflow = b.run(&[FLAGS, &["--sweep", "--digital-bin", "./missing-compiler"]].concat());
    assert!(!overflow.status.success() && overflow.stdout.is_empty());
    assert!(
        String::from_utf8_lossy(&overflow.stderr).contains("cosim sweep point count overflow"),
        "{overflow:?}"
    );
}

#[test]
fn scalar_sweep_rejects_axis_collision_and_discards_staged_rows_on_late_error() {
    let b = bench();
    b.put("map.json", r#"{"schema_version":3,"structure":{"ports":{"a2d_real":[{"port":"sense","node":"out"}],"d2a_real":[{"port":"drive","node":"pad","r_ohm":100}]}}}"#);
    let deck = "scalar sweep
.param point=1
Vout out 0 1
Rpad pad 0 1k
.step param point list 1 2
.tran 1p 8p";
    for (deck, error) in [
        (deck.to_owned(), "duplicate cosim output column \"point\""),
        (
            format!(
                "{}
.if (k>1)
.meas tran late max v(out)
.endif",
                deck.replace("param point", "param k")
            ),
            "inconsistent sweep output columns",
        ),
    ] {
        b.put("dut.sp", &deck);
        for format in ["csv", "json"] {
            let mut args = vec![
                "cosim",
                "--sweep",
                "--netlist",
                "dut.sp",
                "--sv",
                "dut.sv",
                "--top",
                "dut",
                "--connect",
                "map.json",
            ];
            if format == "json" {
                args.push("--json");
            }
            let out = b.run(&args);
            assert!(!out.status.success());
            assert_eq!(out.stdout.is_empty(), format == "csv", "{out:?}");
            assert!(
                String::from_utf8_lossy(&out.stderr).contains(error),
                "{out:?}"
            );
        }
    }
}
