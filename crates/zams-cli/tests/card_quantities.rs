//! Card values and physical totals at public command boundaries.
#[path = "support/test_dir.rs"]
mod test_dir;

use std::{fs, process::Command};

fn run(deck: &str, args: &[&str]) -> String {
    let dir = test_dir::create("card-quantities");
    fs::write(dir.join("case.sp"), deck).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .args(args)
        .current_dir(&dir)
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    assert!(output.status.success(), "{args:?} {output:?}");
    String::from_utf8(output.stdout).unwrap()
}

fn close(got: f64, expected: f64, tol: f64) {
    assert!(
        (got - expected).abs() <= tol * expected.abs(),
        "{got} vs {expected}"
    );
}

#[test]
fn resistor_readback_preserves_card_and_total_laws() {
    for (part, name, effective) in [
        ("R1 in o 1k m=2", "r1", 500.),
        ("X1 in o cell m=2", "r.x1.r1", 500.),
        ("R1 in o 1k tc1=5m", "r1", 1500.),
        ("R1 in o 1k tc2=1e-4 m=4", "r1", 500.),
    ] {
        let deck = format!(
            "readback
V1 in 0 1
{part}
R2 o 0 1k
.subckt cell p q
R1 p q 1k
.ends
.temp 127
.control
op
print v(o) @{name}[resistance] @{name}[r] @{name}[g] @{name}[i] @{name}[p]
let r0=@{name}[resistance]
alter @{name}[resistance]=r0
op
print v(o)
.endc
.end"
        );
        let text = run(&deck, &["case.sp"]);
        let values = text
            .lines()
            .filter_map(|s| s.split_once(" = ")?.1.trim().parse::<f64>().ok())
            .collect::<Vec<_>>();
        let current = 1. / (1000. + effective);
        let v = 1000. * current;
        let expected = [
            v,
            1000.,
            1000.,
            0.001,
            current,
            current * current * effective,
            v,
        ];
        assert_eq!(values.len(), expected.len(), "{text}");
        for (x, y) in values.into_iter().zip(expected) {
            close(x, y, 1e-5);
        }
    }
}

#[test]
fn aging_passive_temperature_matches_reloaded_decks() {
    for card in [
        "1k tc1=3m",
        "1k tc2=30u",
        "2k m=2 tc1=3m tc2=30u",
        "film",
        "1k tc1=3m temp=60",
        "1k tc1=3m dtemp=10",
    ] {
        let solve = |temp: f64, threads| {
            let text = run(
                &format!(
                    "aging
Vdd rail 0 1.5
Vg g 0 1
Rs rail src {card}
.model film r res=1k tc1=3m tc2=30u
Rl src out 1k
Mtop out g 0 0 nch w=1u l=1u
.model nch NMOS(level=1 vto=0.4 kp=200u lambda=0.05)
.temp {temp}
.op
.end"
                ),
                &[
                    "aging",
                    "--sens",
                    "--netlist",
                    "case.sp",
                    "--threads",
                    threads,
                ],
            );
            let metrics = text
                .lines()
                .find(|s| s.starts_with("delta_metric="))
                .unwrap()
                .split_whitespace()
                .map(|s| s.split_once('=').unwrap().1.parse::<f64>().unwrap())
                .collect::<Vec<_>>();
            let row = text
                .lines()
                .find(|s| s.starts_with("temperature_k "))
                .unwrap()
                .split_whitespace()
                .collect::<Vec<_>>();
            (
                metrics,
                [2, 4, 5, 6, 7].map(|i| row[i].parse::<f64>().unwrap()),
            )
        };
        let center = solve(60., "1");
        assert_eq!(center, solve(60., "4"));
        let lo = solve(59.75, "1").0;
        let hi = solve(60.25, "1").0;
        for (i, slope) in center.1.into_iter().enumerate() {
            close(slope, (hi[i] - lo[i]) / 0.5, 5e-4);
        }
    }
}

#[test]
fn osdi_default_copies_compose_with_nested_instances() {
    for key in ["m", "$mfactor"] {
        for (local, copies) in [("", "12"), ("m=5", "30"), ("$mfactor=4", "24")] {
            for part in ["N1 p 0", "M1 p p 0 0"] {
                let deck = zams_solve::parse_spice_str(
                    &format!(
                        "copies
.param copies=2
.model md rva {key}={{copies}}
.subckt cell p params: copies=8
{part} md {local}
.ends
.subckt outer p
Xinner p cell m=2
.ends
Xtop x outer m=3
.end"
                    ),
                    None,
                )
                .unwrap();
                let args = &deck.elements()[0].args;
                assert_eq!(
                    args.last().unwrap(),
                    copies,
                    "{key} {part} {local} {args:?}"
                );
            }
        }
    }
}

#[test]
fn psp_saved_quantities_match_native_parallel_model() {
    let Some(dir) = std::env::var_os("ZAMS_OSDI_DIR").map(std::path::PathBuf::from) else {
        return;
    };
    let Some(lib) = [dir.join("osdi/psp103.osdi"), dir.join("psp103.osdi")]
        .into_iter()
        .find(|p| p.is_file())
    else {
        return;
    };
    let measure = |local: &str, inherited: usize| {
        let keys = "id ids ide is ise gm gds cgg rout sid sfl sig beff vgs vth leff";
        let save = keys
            .split_whitespace()
            .map(|k| format!("@m.x1.m1[{k}]"))
            .collect::<Vec<_>>()
            .join(" ");
        let csv = run(
            &format!(
                "PSP copies
.model np psp103va type=1
.subckt cell d g
M1 d g 0 0 np w=10u l=1u {local}
.ends
Vd d 0 1.2
Vg g 0 0.8
X1 d g cell m={inherited}
.save i(Vd) {save}
.op
.end"
            ),
            &["op", "case.sp", "--osdi", lib.to_str().unwrap()],
        );
        csv.lines()
            .last()
            .unwrap()
            .split(',')
            .map(|x| x.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let reference = measure("mult=3", 1);
    for values in [measure("m=3", 1), measure("", 3), measure("mult=1.5", 2)] {
        close(values[1], -values[0], 1e-8);
        close(values[7] * values[9], 1., 1e-8);
        for (&got, &expected) in values.iter().zip(&reference) {
            close(got, expected, 1e-8);
        }
    }
}

#[test]
fn native_mos_current_charge_and_derivatives_follow_copy_count() {
    let Some(dir) = std::env::var_os("ZAMS_OSDI_DIR").map(std::path::PathBuf::from) else {
        return;
    };
    for (library, model) in [
        ("bsimbulk", "bsimbulk"),
        ("bsimcmg", "bsimcmg_va"),
        ("bsimsoi", "bsimsoi_va"),
    ] {
        let path = format!("{library}.osdi");
        let Some(lib) = [dir.join("osdi").join(&path), dir.join(&path)]
            .into_iter()
            .find(|p| p.is_file())
        else {
            continue;
        };
        let measure = |copies| {
            let csv = run(
                &format!(
                    "native
.model np {model}
Vd d 0 1.2
Vg g 0 0.8
M1 d g 0 0 np m={copies}
.save i(Vd) @m1[ids] @m1[cgg] @m1[qg] @m1[gm] @m1[gds]
.op
.end"
                ),
                &["op", "case.sp", "--osdi", lib.to_str().unwrap()],
            );
            csv.lines()
                .last()
                .unwrap()
                .split(',')
                .map(|x| x.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        };
        for (total, single) in measure(3).into_iter().zip(measure(1)) {
            close(total, 3. * single, 1e-10);
        }
    }
}
