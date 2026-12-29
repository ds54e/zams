#[path = "../support/char28.rs"]
mod support;
use std::{fs, process::Command};
use support::Case;
const SPEC: &str = "netlist=\"rail.sp\"\n[macro]\nname=\"Rail\"\nsupplies=[\"vdd:1\",\"aux:0.8\"]";
#[test]
fn independent_two_rail_divider() {
    let dir = Case::new();
    let deck = "* divider\nr1 vdd mid 50k\nr2 mid 0 50k\nr3 aux 0 200k\nrin a 0 10k\n";
    fs::write(dir.0.join("rail.sp"), format!("{deck}.end\n")).unwrap();
    let has_sta = crate::oracle::sta().is_some();
    let (lib, json) = dir.run(
        &format!("{SPEC}\npins=[\"a:input:vdd\"]\nstates=[\"0\",\"1\"]"),
        if has_sta {
            &["--strict-external-check"]
        } else {
            &[]
        },
    );
    for attr in [
        "is_macro_cell : true",
        "voltage_map (aux, 0.8)",
        "pg_pin (vdd)",
        "related_pg_pin : \"aux\"",
        "nom_temperature : 27",
    ] {
        assert!(lib.contains(attr));
    }
    assert!(json.contains("\"input_w\":0.0001"));
    let expected = 1. / 100000. + 0.8 * 0.8 / 200000.;
    let results = json
        .split("\"leakage_w\":")
        .skip(1)
        .map(|p| p.split(',').next().unwrap().parse::<f64>().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(results.len(), 2);
    for &measured in &results {
        assert!((measured - expected).abs() < 1e-17);
    }
    let Some(ngspice) = crate::oracle::ngspice() else {
        return;
    };
    for gmin in ["1e-12", "1e-13"] {
        fs::write(dir.0.join("ref.sp"),format!("{deck}v1 vdd 0 1\nv2 aux 0 0.8\nva a 0 1\n.options gmin={gmin}\n.control\nop\nlet watts=-i(v1)-0.8*i(v2)\nprint watts\nquit\n.endc\n.end\n")).unwrap();
        let out = Command::new(&ngspice)
            .current_dir(&dir.0)
            .args(["-n", "-b", "ref.sp"])
            .output()
            .unwrap();
        assert!(out.status.success());
        let log = String::from_utf8(out.stdout).unwrap();
        let ng = log
            .split_once("watts = ")
            .unwrap()
            .1
            .split_whitespace()
            .next()
            .unwrap()
            .parse::<f64>()
            .unwrap();
        for &measured in &results {
            assert!((measured - ng).abs() <= 1e-12_f64.max(0.03 * ng.abs()));
        }
    }
}
#[test]
fn timing_macro_cannot_assume_omitted_truth_table_rows_are_low() {
    let dir = Case::new();
    fs::write(
        dir.0.join("buf.sp"),
        "* y follows a for both b levels\nR1 vdd 0 1k\nCa a 0 10f\nCb b 0 20f\nEbuf d 0 a 0 1\nRy d y 1k\n.end\n",
    )
    .unwrap();
    let spec = r#"netlist="buf.sp"
slews_ps=[30]
loads_ff=[10]
[macro]
name="Buf"
supplies=["vdd:1"]
pins=["a:input:vdd","b:input:vdd","y:output:vdd"]
states=["00","10","01","11"]
arcs=["a:y:00"]"#;
    let (lib, _) = dir.run(spec, &[]);
    assert!(lib.contains(r#"function : "(a & !b) | (a & b)";"#));
    let incomplete = spec.replace(r#","01","11""#, "");
    let out = dir.command(&incomplete).output().unwrap();
    assert_eq!(out.status.code(), Some(3), "{out:?}");
    assert!(String::from_utf8_lossy(&out.stdout).contains("complete truth table"));
    assert_eq!(fs::read_to_string(dir.0.join("cell.lib")).unwrap(), lib);
}

#[test]
fn macro_hidden_limit_requires_a_declared_unchanged_output() {
    let dir = Case::new();
    fs::write(
        dir.0.join("nand.sp"),
        include_str!("../../../../tests/fixtures/issues/1161/nand.sp"),
    )
    .unwrap();
    let nand = include_str!("../../../../tests/fixtures/issues/1161/m.toml");
    let spec =
        format!("max_hidden_j=1e-30\nslews_ps=[20,40]\nloads_ff=[10,20]\nmax_step_ps=1\n{nand}");
    let mixed = spec.replace(r#""a:y:01""#, r#""a:y:01","a:y:00""#);
    let (lib, _) = dir.run(&mixed.replace("1e-30", "1e-12"), &[]);
    assert!(lib.contains("rise_power (passive)"));
    for (input, exit, reason) in [
        (
            spec.replace(r#""a:y:01""#, ""),
            3,
            "max_hidden_j requires a hidden arc",
        ),
        (spec, 3, "max_hidden_j requires a hidden arc"),
        (mixed, 1, "hidden J"),
    ] {
        let [one, four] = ["1", "4"].map(|workers| {
            let out = dir
                .command(&input)
                .args(["--threads", workers])
                .env("RAYON_NUM_THREADS", workers)
                .output()
                .unwrap();
            assert_eq!(out.status.code(), Some(exit), "{out:?}");
            assert!(
                String::from_utf8_lossy(&out.stderr).contains(reason),
                "{out:?}"
            );
            assert_eq!(fs::read_to_string(dir.0.join("cell.lib")).unwrap(), lib);
            String::from_utf8(out.stdout).unwrap().replacen(
                &format!(r#""threads":{workers}"#),
                r#""threads":1"#,
                1,
            )
        });
        assert_eq!(one, four);
    }
}

#[test]
fn issue_1161_macro_inputs_without_arcs_measure_charge() {
    let dir = Case::new();
    fs::write(
        dir.0.join("nand.sp"),
        include_str!("../../../../tests/fixtures/issues/1161/nand.sp"),
    )
    .unwrap();
    let spec = include_str!("../../../../tests/fixtures/issues/1161/m.toml");
    for (arcs, timing) in [(r#"["a:y:01"]"#, 1), ("[]", 0)] {
        let (lib, report) = dir.run(&spec.replace(r#"["a:y:01"]"#, arcs), &[]);
        assert!(report.contains(r#""warnings":[]"#), "{report}");
        assert_eq!(lib.matches("timing ()").count(), timing);
        assert_eq!(lib.matches("internal_power ()").count(), timing);
        for pin in ["a", "b"] {
            let block = lib.split_once(&format!("pin ({pin})")).unwrap().1;
            let value = block
                .lines()
                .nth(1)
                .unwrap()
                .trim()
                .strip_prefix("capacitance : ")
                .unwrap()
                .trim_end_matches(';')
                .parse::<f64>()
                .unwrap();
            // A 1 V ramp transfers about 2.4 fC. The maximum over both
            // edges and declared input states can differ by a few percent.
            assert!((value - 0.0024).abs() < 0.00012, "{pin}: {value} pF");
        }
    }
}

#[test]
fn issue_1161_leakage_only_macro_uses_declared_pairs_and_pin_rail() {
    let dir = Case::new();
    fs::write(
        dir.0.join("rail.sp"),
        "* no output pins\nR1 vdd 0 1k\nR2 aux 0 1k\nCa a 0 10f\nRa a 0 1meg\nCb b 0 20f\n.end\n",
    )
    .unwrap();
    let spec = format!(
        r#"{SPEC}
pins=["a:input:aux","b:input:vdd"]
states=["10","00"]
arcs=[]"#
    );
    let (lib, report) = dir.run(&spec, &[]);
    let cap = lib
        .split_once("capacitance : ")
        .unwrap()
        .1
        .split(';')
        .next()
        .unwrap();
    assert!((cap.parse::<f64>().unwrap() - 0.01).abs() < 1e-10, "{lib}");
    assert!(!lib.split_once("pin (b)").unwrap().1.contains("capacitance"));
    assert!(report.contains("input b capacitance omitted"), "{report}");
}

#[test]
fn macro_pin_charge_and_rail_energy_use_the_current_on_each_ramp_segment() {
    let dir = Case::new();
    // The isolated RC changes the adaptive mesh without loading a or vdd.
    // Ca transfers 10 fC and the 1 V rail delivers -10/+10 fJ per edge.
    fs::write(
        dir.0.join("cap.sp"),
        "* rail capacitor\nR1 vdd 0 1k\nCa a vdd 10f\nEbuf d 0 a 0 1\nRz d z 1k\nCz z 0 10f\nRy y 0 1k\n.end\n",
    )
    .unwrap();
    let spec = r#"netlist="cap.sp"
max_hidden_j=1.003e-14
slews_ps=[6]
loads_ff=[10]
[macro]
name="Buf"
supplies=["vdd:1"]
pins=["a:input:vdd","y:output:vdd"]
states=["0","1"]
arcs=["a:y:0"]"#;
    let (lib, _) = dir.run(spec, &[]);
    for (field, expected) in [
        ("capacitance : ", 0.01),
        ("rise_power (passive) { values (\"", -0.01),
        ("fall_power (passive) { values (\"", 0.01),
    ] {
        let value = lib
            .split_once(field)
            .unwrap()
            .1
            .split([';', '"'])
            .next()
            .unwrap();
        assert!(
            (value.parse::<f64>().unwrap() - expected).abs() < 1e-10,
            "{field}{value}"
        );
    }
}

#[test]
fn macro_fallback_count_is_independent_of_worker_assignment() {
    let dir = Case::new();
    let spec = r#"netlist="buf.sp"
slews_ps=[30]
loads_ff=[0,10,20]
[macro]
name="Buf"
supplies=["vdd:1"]
pins=["a:input:vdd","y:output:vdd"]
states=["0","1"]
arcs=["a:y:0"]"#;
    // Zero load requires a fresh build for each edge. A switch forces
    // that same fallback for every nonzero load too.
    for (extra, expected) in [
        ("", 2),
        (
            "S1 vdd k vdd 0 sw\n.model sw sw(ron=10 roff=10000 vt=0.5)\nRsw k 0 1k",
            6,
        ),
    ] {
        fs::write(
            dir.0.join("buf.sp"),
            format!("* buffer\nR1 vdd 0 1k\nCa a 0 10f\nEbuf d 0 a 0 1\nRy d y 1k\nCy y 0 5f\n{extra}\n.end\n"),
        )
        .unwrap();
        let (cold, _) = dir.run(spec, &["--cold"]);
        for n in ["1", "4"] {
            let (lib, report) = dir.run(spec, &["--threads", n]);
            assert_eq!(lib, cold);
            assert!(
                report.contains(&format!(r#""fallback_builds":{expected},"#)),
                "{report}"
            );
        }
    }
}

#[test]
fn reverse_diode_gmin_dominates() {
    let dir = Case::new();
    fs::write(
        dir.0.join("rail.sp"),
        "* reverse diode\n.model d0 d(is=1e-25)\nd1 0 vdd d0\nr2 aux 0 1e20\n.end\n",
    )
    .unwrap();
    let o = dir.command(SPEC).output().unwrap();
    assert_eq!(o.status.code(), Some(5));
    assert!(String::from_utf8_lossy(&o.stdout).contains("gmin dominated"));
    assert!(!dir.0.join("cell.lib").exists());
}

// A loaded internal inverter switches behind a quiet macro output. Compare
// with independent ngspice operating points and timestep convergence.
#[test]
fn sky130_and_sg13g2_hidden_energy() {
    let root = match zams_cli::env_compat::osdi_dir(None) {
        Ok(root)
            if root
                .join("pdk_models/sky130-models/models/parameters/lod.spice")
                .is_file() =>
        {
            root
        }
        _ => {
            assert_ne!(
                std::env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref(),
                Ok("1")
            );
            return;
        }
    };
    let Some(ngspice) = crate::oracle::ngspice() else {
        return;
    };
    if crate::oracle::sta().is_none() {
        return;
    }
    for (v, template) in [
        (1.8, include_str!("../support/char28/sky.sp")),
        (1.2, include_str!("../support/char28/ihp.sp")),
    ] {
        let dir = Case::new();
        let deck = template.replace("@bundle@", root.to_str().unwrap());
        fs::write(dir.0.join("macro.sp"), &deck).unwrap();
        let spec=format!("netlist=\"macro.sp\"\nslews_ps=[30]\nloads_ff=[10]\n[macro]\nname=\"Quiet\"\nsupplies=[\"vdd:{v}\"]\npins=[\"a:input:vdd\",\"y:output:vdd\"]\nstates=[\"0\",\"1\"]\narcs=[\"a:y:0\"]");
        let (lib, json) = dir.run(&spec, &["--strict-external-check"]);
        let dc = json
            .split_once("\"measurements\":[")
            .unwrap()
            .1
            .split("\"leakage_w\":")
            .skip(1)
            .map(|p| p.split(',').next().unwrap().parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        let mut lines = deck.lines();
        let title = lines.next().unwrap();
        let loader = lines.next().unwrap();
        let load = if loader.contains("psp103") {
            loader
        } else {
            ""
        };
        let body = lines
            .take_while(|l| *l != ".end")
            .collect::<Vec<_>>()
            .join("\n");
        let mut total = 0.;
        let mut reference = 0.;
        for (i, edge) in ["rise", "fall"].into_iter().enumerate() {
            let measured = lib
                .split_once(&format!("{edge}_power (passive) {{ values (\""))
                .unwrap()
                .1
                .split('"')
                .next()
                .unwrap()
                .parse::<f64>()
                .unwrap()
                * 1e-12;
            let (a, b) = if i == 0 { (0., v) } else { (v, 0.) };
            let mut previous = None;
            for step in [0.2, 0.1] {
                let net = format!(
                    "{title}
{body}
vrail vdd 0 {v}
va a 0 pwl(25p {a} 75p {b})
cl y 0 10f
.options gmin=1e-12 reltol=1e-6
.control
{load}
set numdgt=15
op
print i(vrail)
alter va dc={b}
op
print i(vrail)
reset
tran {step}p 675p 0 {step}p
meas tran charge integ i(vrail) from=0 to=675p
quit
.endc
.end\n"
                );
                fs::write(dir.0.join("ng.sp"), net).unwrap();
                let o = Command::new(&ngspice)
                    .current_dir(&dir.0)
                    .args(["-n", "-b", "ng.sp"])
                    .output()
                    .unwrap();
                assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
                let log = String::from_utf8(o.stdout).unwrap();
                let read = |key: &str| {
                    log.lines()
                        .filter_map(|l| l.split_once('='))
                        .filter(|(k, _)| k.trim() == key)
                        .map(|(_, v)| v.split_whitespace().next().unwrap().parse::<f64>().unwrap())
                        .collect::<Vec<_>>()
                };
                let currents = read("i(vrail)");
                for k in 0..2 {
                    let p = -currents[k] * v;
                    assert!((dc[i ^ k] - p).abs() <= 1e-12_f64.max(0.03 * p.abs()));
                }
                let energy =
                    v * (-read("charge")[0] + currents[0] * 50e-12 + currents[1] * 625e-12);
                if let Some(old) = previous {
                    assert!(f64::abs(energy - old) < 0.005 * energy.abs());
                }
                previous = Some(energy);
                assert!(
                    (measured - energy).abs() < 0.03 * energy.abs(),
                    "{title} {edge} {measured} vs {energy}"
                );
            }
            total += measured;
            reference += previous.unwrap();
        }
        assert!((total - reference).abs() < 0.03 * reference.abs());
    }
}

#[test]
fn issue_940_macro_preserves_signed_delays_on_one_grid() {
    let dir = Case::new();
    fs::write(
        dir.0.join("cell.sp"),
        include_str!("../../../../tests/fixtures/issues/0940/cell.sp"),
    )
    .unwrap();
    let spec = include_str!("../../../../tests/fixtures/issues/0940/macro.toml")
        .replace("[200]", "[10,200]");
    let (lib, _) = dir.run(&spec, &[]);
    let table = lib
        .split_once("cell_fall (delay)")
        .unwrap()
        .1
        .split_once('}')
        .unwrap()
        .0;
    let delays: Vec<f64> = table
        .split('"')
        .skip(1)
        .step_by(2)
        .map(|value| value.parse().unwrap())
        .collect();
    assert_eq!(delays.len(), 2);
    // The slow edge trips the inverter before the input reaches 50%.
    assert!((delays[0] - 0.000139).abs() < 1e-5, "{delays:?}");
    assert!((delays[1] + 0.072515).abs() < 1e-4, "{delays:?}");
}
