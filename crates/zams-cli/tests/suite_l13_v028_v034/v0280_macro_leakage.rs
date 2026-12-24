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
    let has_sta = ["sta", "opensta"].iter().any(|name| {
        matches!(
            Command::new(name).arg("-version").output(),
            Ok(o) if o.status.success()
        )
    });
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
    for gmin in ["1e-12", "1e-13"] {
        fs::write(dir.0.join("ref.sp"),format!("{deck}v1 vdd 0 1\nv2 aux 0 0.8\nva a 0 1\n.options gmin={gmin}\n.control\nop\nlet watts=-i(v1)-0.8*i(v2)\nprint watts\nquit\n.endc\n.end\n")).unwrap();
        let out = match Command::new("ngspice")
            .current_dir(&dir.0)
            .args(["-n", "-b", "ref.sp"])
            .output()
        {
            Ok(out) => out,
            Err(err) if err.kind() == std::io::ErrorKind::NotFound => break,
            Err(err) => panic!("failed to spawn ngspice: {err}"),
        };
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
                let o = Command::new("ngspice")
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
