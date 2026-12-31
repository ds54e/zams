//! Exercise public generation, parse the published early/late Liberty tables
//! and compare each serialized number with independent transient statistics.
#[path = "support/cold_cli.rs"]
mod cold_cli;
#[allow(dead_code)]
#[path = "support/oracle.rs"]
mod oracle;

use cold_cli::Bench;
use std::{collections::BTreeMap, fs, process::Command};
use zams_cli::cosim_config::reader::Json;

type Fields<'a> = BTreeMap<String, &'a str>;

fn fields(text: &str) -> Fields<'_> {
    let mut fields = BTreeMap::new();
    let mut parser = Json::new(text, "LVF report");
    parser
        .object(|key, j| {
            let start = j.rest();
            j.skip_value(32)?;
            fields.insert(key.into(), start[..start.len() - j.rest().len()].trim());
            Ok(())
        })
        .unwrap();
    assert!(parser.rest().is_empty());
    fields
}

fn table(arc: &str, name: &str, side: &str, rows: usize, cols: usize) -> Vec<f64> {
    let key = format!("ocv_sigma_{name} (delay) {{ sigma_type : {side}; values (");
    assert_eq!(arc.matches(&key).count(), 1, "{key}");
    let body = arc
        .split_once(&key)
        .unwrap()
        .1
        .split_once("); }")
        .unwrap()
        .0;
    let mut values = Vec::new();
    for row in body.split('"').skip(1).step_by(2) {
        let row: Vec<f64> = row.split(',').map(|x| x.trim().parse().unwrap()).collect();
        assert_eq!(row.len(), cols);
        assert!(row.iter().all(|v| v.is_finite() && *v > 0.));
        values.extend(row);
    }
    assert_eq!(values.len(), rows * cols);
    values
}

fn audited(
    b: &Bench,
    workers: &str,
    pins: &[&str],
    slews: &[f64],
    loads: &[f64],
) -> (String, String) {
    let sta = oracle::sta();
    let mut args = vec![
        "char",
        "--liberty",
        "cell.toml",
        "--out",
        "cell.lib",
        "--format",
        "json",
        "--lvf",
        "--lvf-mc",
        "1000",
        "--lvf-seed",
        "1",
        "--threads",
        workers,
    ];
    if let Some(program) = &sta {
        let version = Command::new(program).arg("-version").output().unwrap();
        assert!(version.status.success());
        assert_eq!(String::from_utf8_lossy(&version.stdout).trim(), "3.1.0");
        args.push("--strict-external-check");
    }
    let report = b.ok(&args);
    let lib = b.text("cell.lib");
    let payload = fields(fields(&report)["payload"]);
    if let Some(program) = sta {
        // The CLI's strict validator runs read_liberty on these bytes, checks
        // the loaded library and cell count, and rejects warnings and errors.
        assert_eq!(
            payload["external_check"],
            format!(r#""{}""#, program.display())
        );
        println!("OpenSTA 3.1.0 read_liberty passed with {workers} worker(s)");
    } else {
        eprintln!("sta absent from PATH, skipping live OpenSTA assertion");
    }
    let lvf = fields(payload["lvf"]);
    let points = Json::new(lvf["points"], "LVF points")
        .array(|j| {
            let start = j.rest();
            j.skip_value(16)?;
            Ok(fields(&start[..start.len() - j.rest().len()]))
        })
        .unwrap();
    let size = slews.len() * loads.len();
    assert_eq!(points.len(), pins.len() * 2 * size);
    for key in ["attempted_samples", "valid_samples"] {
        assert_eq!(lvf[key], (points.len() * 1_000).to_string());
    }
    assert_eq!(lvf["failed_samples"], "0");
    assert_eq!(lvf["seed"], "1");
    let arcs: Vec<_> = lib.split("      timing () {").skip(1).collect();
    assert_eq!(arcs.len(), pins.len());
    let mut worst = 0_f64;
    for (a, arc) in arcs.iter().enumerate() {
        assert!(arc.starts_with(&format!(" related_pin : \"{}\";", pins[a])));
        assert_eq!(arc.matches("ocv_sigma_").count(), 8);
        for (i, edge) in ["rise", "fall"].iter().enumerate() {
            for (name, metric) in [
                (format!("cell_{edge}"), "delay"),
                (format!("{edge}_transition"), "transition"),
            ] {
                let read = |side| table(arc, &name, side, slews.len(), loads.len());
                let early = read("early");
                assert_eq!(early, read("late"));
                for (j, ns) in early.into_iter().enumerate() {
                    let p = &points[(2 * a + i) * size + j];
                    let number = |key: &str| p[key].parse::<f64>().unwrap();
                    assert_eq!(p["pin"], format!("\"{}\"", pins[a]));
                    assert_eq!(p["rise"], (i == 0).to_string());
                    assert_eq!(number("slew_s"), slews[j / loads.len()] * 1e-12);
                    assert_eq!(number("load_f"), loads[j % loads.len()] * 1e-15);
                    assert_eq!(p["attempted_samples"], "1000");
                    assert_eq!(p["valid_samples"], "1000");
                    assert_eq!(p["failed_samples"], "0");
                    let sigma = number(&format!("{metric}_sigma_s"));
                    let mc = number(&format!("mc_{metric}_sigma_s"));
                    assert!(mc.is_finite() && mc > 0.);
                    assert!((ns * 1e-9 - sigma).abs() <= 1e-14 * sigma);
                    let relative = (ns * 1e-9 - mc).abs() / mc;
                    assert!(relative <= 0.10, "{name} {relative} at {p:?}");
                    worst = worst.max(relative);
                }
            }
        }
    }
    let digest = lvf["audit_digest"].trim_matches('"');
    assert_eq!(digest.len(), 64);
    assert!(digest.bytes().all(|b| b.is_ascii_hexdigit()));
    println!(
        "{} valid SPICE samples, 0 failures, worst relative error {:.3}%, digest {digest}",
        lvf["valid_samples"],
        100. * worst
    );
    (lib, digest.to_owned())
}

const INV: &str = r#"cell = "INV"
slews_ps = [18, 12]
loads_ff = [8, 4]
settle_ps = 70
"#;

#[test]
fn lvf_inverter_mc_grid_opensta_and_worker_determinism() {
    let b = Bench::new();
    fs::write(b.0.join("cell.toml"), INV).unwrap();
    let run = |workers| audited(&b, workers, &["a"], &[12., 18.], &[4., 8.]);
    let (serial, digest) = run("1");
    let (parallel, parallel_digest) = run("4");
    assert_eq!(digest, parallel_digest);
    assert_eq!(serial, parallel);

    // Every non-LVF byte, including the original CCS vectors, must survive.
    let args = ["char", "--liberty", "cell.toml", "--out", "plain.lib"];
    b.ok(&args);
    let mut nominal = String::new();
    let mut sigma = false;
    for line in serial.split_inclusive('\n') {
        sigma |= line.trim_start().starts_with("ocv_sigma_");
        if !sigma {
            nominal.push_str(line);
        } else if line.ends_with("); }\n") {
            sigma = false;
        }
    }
    assert_eq!(nominal, b.text("plain.lib"));
    b.ok(&[&args[..], &["--lvf"]].concat());
    assert_eq!(serial, b.text("plain.lib"));
}

#[test]
fn lvf_shared_model_nand2_mc_both_conditional_arcs() {
    let b = Bench::new();
    b.deck(
        ".model n nmos level=1 vto=0.32 kp=200u lambda=0.02 cox=3m cgso=1e-10 cgdo=1e-10
.model p pmos level=1 vto=-0.32 kp=200u lambda=0.02 cox=3m cgso=1e-10 cgdo=1e-10
mn1 y a stack 0 n w=2u l=100n
mn2 stack b 0 0 n w=2u l=100n
mp1 y a vdd vdd p w=1u l=100n
mp2 y b vdd vdd p w=1u l=100n
c1 stack 0 0.4f",
    );
    fs::write(
        b.0.join("cell.toml"),
        r#"cell = "NAND2"
netlist = "case.sp"
slews_ps = [12]
loads_ff = [5]
settle_ps = 70
"#,
    )
    .unwrap();
    let (lib, _) = audited(&b, "4", &["a", "b"], &[12.], &[5.]);
    assert!(lib.contains(r#"related_pin : "a"; when : "b";"#));
    assert!(lib.contains(r#"related_pin : "b"; when : "a";"#));
}

#[test]
fn issue_1512_dff_lvf_keeps_nominal_clock_load() {
    let b = Bench::new();
    fs::write(
        b.0.join("cell.toml"),
        "cell = \"DFF\"\nslews_ps = [20]\nloads_ff = [5]\nsettle_ps = 200\n",
    )
    .unwrap();
    b.ok(&[
        "char",
        "--liberty",
        "cell.toml",
        "--out",
        "cell.lib",
        "--lvf",
    ]);
    let lib = b.text("cell.lib");
    for name in [
        "cell_rise",
        "cell_fall",
        "rise_transition",
        "fall_transition",
    ] {
        assert_eq!(
            table(&lib, name, "early", 1, 1),
            table(&lib, name, "late", 1, 1)
        );
    }
}

#[test]
fn lvf_preserves_xor2_input_contacts_and_arc_conditions() {
    let b = Bench::new();
    fs::write(
        b.0.join("cell.toml"),
        "cell = \"XOR2\"\nslews_ps = [18]\nloads_ff = [9]\nsettle_ps = 120\n",
    )
    .unwrap();
    b.ok(&[
        "char",
        "--liberty",
        "cell.toml",
        "--out",
        "cell.lib",
        "--lvf",
        "--threads",
        "4",
    ]);
    let lib = b.text("cell.lib");
    let arcs: Vec<_> = lib.split("      timing () {").skip(1).collect();
    assert_eq!(arcs.len(), 4);
    for (arc, condition) in arcs.iter().zip(["!b", "b", "!a", "a"]) {
        assert!(arc
            .lines()
            .next()
            .unwrap()
            .contains(&format!("when : \"{condition}\"")));
        assert_eq!(arc.matches("ocv_sigma_").count(), 8);
    }
}

#[test]
fn lvf_rejects_bad_covariance_and_never_publishes_a_failed_draw() {
    let b = Bench::new();
    fs::write(b.0.join("cell.toml"), INV).unwrap();
    fs::write(b.0.join("cell.lib"), "prior").unwrap();
    let args = [
        "char",
        "--liberty",
        "cell.toml",
        "--out",
        "cell.lib",
        "--lvf",
    ];
    for invalid in [
        &["--lvf-avt", "-0.1"][..],
        &["--lvf-abeta", "NaN"],
        &["--lvf-avt", "0", "--lvf-abeta", "0"],
        &["--lvf-rho", "1.01"],
        &["--lvf-rho", "-inf"],
        &["--lvf-mc", "999"],
    ] {
        let log = b.error(&[&args[..], invalid].concat());
        assert!(
            log.contains("sigma or covariance") || log.contains("at least 1000"),
            "{log}"
        );
        assert_eq!(b.text("cell.lib"), "prior");
    }
    // A very large threshold offset prevents switching on the first real
    // transient. Keep the unmodified destination and all attempt counts.
    let bad = ["--lvf-avt", "4", "--lvf-mc", "1000", "--format", "json"];
    let result = b.run(&[&args[..], &bad].concat(), false);
    let text = String::from_utf8(result.stdout).unwrap();
    let doc = fields(&text);
    assert_eq!(doc["status"], r#""FAIL""#);
    let payload = fields(doc["payload"]);
    assert!(payload["error"].contains("sample 0"), "{text}");
    let lvf = fields(payload["lvf"]);
    assert_eq!(lvf["attempted_samples"], "1");
    assert_eq!(lvf["valid_samples"], "0");
    assert_eq!(lvf["failed_samples"], "1");
    assert_eq!(b.text("cell.lib"), "prior");
}

#[test]
fn lvf_and_power_use_each_corners_own_voltage_and_audit() {
    let b = Bench::new();
    fs::write(
        b.0.join("cell.toml"),
        r#"cell = "INV"
slews_ps = [18]
loads_ff = [5]
settle_ps = 200
[[corners]]
name = "TT"
vdd = 1.0
temp_c = 27
[[corners]]
name = "FF"
vdd = 1.1
temp_c = 10
"#,
    )
    .unwrap();
    let text = b.ok(&[
        "char",
        "--liberty",
        "cell.toml",
        "--out",
        "cell.lib",
        "--lvf",
        "--power",
        "--power-unit",
        "1uW",
        "--format",
        "json",
    ]);
    let payload = fields(fields(&text)["payload"]);
    let corners = Json::new(payload["corners"], "corner reports")
        .array(|j| {
            let start = j.rest();
            j.skip_value(16)?;
            Ok(fields(&start[..start.len() - j.rest().len()]))
        })
        .unwrap();
    assert_eq!(corners.len(), 2);
    for (corner, (name, vdd)) in corners.iter().zip([("TT", 1.), ("FF", 1.1)]) {
        let lib = b.text(&format!("cell.{name}.lib"));
        assert_eq!(lib.matches("default_operating_conditions").count(), 1);
        assert!(lib.contains(&format!("default_operating_conditions : {name};")));
        assert!(lib.contains(&format!("nom_voltage : {vdd};")));
        assert!(lib.contains(r#"leakage_power_unit : "1uW";"#));
        assert_eq!(lib.matches("ocv_sigma_").count(), 8);
        let audit = fields(corner["lvf"]);
        assert_eq!(audit["points"].matches("delay_sigma_s").count(), 2);
        let digest = zams_cli::pdk_install::sha256_bytes(lib.as_bytes());
        assert_eq!(
            corner["liberty_sha256"].trim_matches('"'),
            zams_cli::pdk_install::hex(&digest)
        );
    }
}
