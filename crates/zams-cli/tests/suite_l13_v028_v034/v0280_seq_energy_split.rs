#[path = "../../src/characterize/cells.rs"]
#[allow(dead_code)]
mod cells;
#[path = "../support/char28.rs"]
mod support;
use support::Case;
use zams_solve::{CircuitBuilder, Config, Simulator, Source, GROUND};

// Independent, uninterrupted VDD integral spanning both transitions.
fn cycle(name: &str, rise: bool) -> f64 {
    let mut b = CircuitBuilder::new();
    cells::stamp(&mut b, cells::cell(name).unwrap());
    let vdd = b.node("vdd");
    let rail = b.voltage(vdd, GROUND, Source::Dc(1.));
    let p = 160e-12;
    let edge = |n: f64, up: bool| {
        let to = f64::from(up);
        [(n * p - 10e-12 / 0.6, 1. - to), (n * p + 10e-12 / 0.6, to)]
    };
    let mut clk = edge(1., true).to_vec();
    clk.extend(edge(2., false));
    clk.extend(edge(4., true));
    let d = b.node("d");
    b.voltage(d, GROUND, Source::Pwl(edge(3., rise).to_vec()));
    let clock = b.node("clk");
    b.voltage(clock, GROUND, Source::Pwl(clk));
    let q = b.node("q");
    b.capacitor(q, GROUND, 10e-15);
    let mut sim = Simulator::new(
        b.build().unwrap(),
        Config {
            max_step: 0.25e-12,
            initial_step: 0.025e-12,
            ..Default::default()
        },
        vec![],
        true,
    )
    .unwrap();
    sim.advance(2.25 * p).unwrap();
    let mut e = 0.;
    let mut start = 0.;
    while sim.time < 7. * p {
        let t = sim.time;
        let i = sim.voltage(rail);
        if t < 3.5 * p {
            sim.step(3.5 * p).unwrap();
            start = sim.voltage(q);
        } else {
            sim.step(7. * p).unwrap();
        }
        e -= (sim.time - t) * (i + sim.voltage(rail)) * 0.5;
    }
    e - if rise {
        10e-15 * (sim.voltage(q) - start)
    } else {
        0.
    }
}
fn emitted(block: &str, edge: &str, iq: &str) -> f64 {
    let read = |s: &str| {
        s.split_once(&format!("{edge}_power ("))
            .unwrap()
            .1
            .split_once("values (\"")
            .unwrap()
            .1
            .split('"')
            .next()
            .unwrap()
            .parse::<f64>()
            .unwrap()
            * 1e-12
    };
    let data = read(
        block
            .split_once(&format!("when : \"!clk & {iq}\""))
            .unwrap()
            .1,
    );
    let clock = read(block.split_once("pin (q)").unwrap().1);
    data + clock
}
#[test]
fn data_plus_clock_matches_unsplit_supply() {
    let (lib, _) = Case::new().run(
        "cells=[\"DFF\",\"LATCH\"]\nslews_ps=[20]\nloads_ff=[10]\nsettle_ps=320",
        &["--threads", "4"],
    );
    for name in ["DFF", "LATCH"] {
        let block = lib.split_once(&format!("cell ({name})")).unwrap().1;
        for (rise, edge, iq) in [(true, "rise", "!iq"), (false, "fall", "iq")] {
            let measured = emitted(block, edge, iq);
            let expected = cycle(name, rise);
            // The entire cycle's leakage is bounded by the maximum DC state.
            let leak = block
                .split("  cell (")
                .next()
                .unwrap()
                .split("; value : ")
                .skip(1)
                .map(|s| s.split(';').next().unwrap().parse::<f64>().unwrap() * 1e-9 * 760e-12)
                .fold(0., f64::max);
            assert!(
                (measured - expected).abs() + leak < 0.01 * expected.abs(),
                "{name} {edge} {measured} {expected}"
            );
        }
    }
}

#[test]
fn live_ngspice_clock_and_data_sum() {
    use std::{fs, process::Command};
    match Command::new("ngspice").arg("--version").output() {
        Ok(_) => {}
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            assert_ne!(
                std::env::var("ZAMS_REQUIRE_NGSPICE").as_deref(),
                Ok("1"),
                "ZAMS_REQUIRE_NGSPICE=1 but ngspice not found"
            );
            return;
        }
        Err(e) => panic!("failed to probe ngspice: {e}"),
    }
    let dir = Case::new();
    for (name, stages) in [
        ("LATCH", "xs d q clk bar vdd store"),
        (
            "DFF",
            "xm d master bar clk vdd store\nxs master q clk bar vdd store",
        ),
    ] {
        let body = format!("{}{stages}\n", include_str!("../support/char28/store.sp"));
        fs::write(dir.0.join("store.sp"), format!("{body}.end\n")).unwrap();
        let (lib,_)=dir.run(&format!("cell=\"{name}\"\nnetlist=\"store.sp\"\nslews_ps=[24]\nloads_ff=[10]\nsettle_ps=360\nmax_step_ps=0.47"),&["--threads","4"]);
        for (up, edge, iq) in [(1, "rise", "!iq"), (0, "fall", "iq")] {
            let measured = emitted(&lib, edge, iq);
            let mut coarse = None;
            for step in [0.2, 0.1] {
                let deck = format!(
                    "{body}
vd d 0 pwl(520p {} 560p {up})
vc clk 0 pwl(160p 0 200p 1 340p 1 380p 0 700p 0 740p 1)
vrail vdd 0 1
cl q 0 10f
.options reltol=1e-6 method=gear
.tran {step}p 1261p 0 {step}p
.meas tran charge integ i(vrail) from=405p to=1260p
.meas tran q1 find v(q) at=630p
.meas tran q2 find v(q) at=1260p
.end\n",
                    1 - up
                );
                fs::write(dir.0.join("oracle.sp"), deck).unwrap();
                let answer = Command::new("ngspice")
                    .current_dir(&dir.0)
                    .args(["-n", "-b", "oracle.sp"])
                    .output()
                    .unwrap();
                assert!(answer.status.success());
                let log = String::from_utf8(answer.stdout).unwrap();
                let read = |name: &str| {
                    log.lines()
                        .filter_map(|line| line.split_once('='))
                        .find(|(k, _)| k.trim() == name)
                        .unwrap()
                        .1
                        .split_whitespace()
                        .next()
                        .unwrap()
                        .parse::<f64>()
                        .unwrap()
                };
                let expected = -read("charge") - f64::from(up) * 1e-14 * (read("q2") - read("q1"));
                if let Some(first) = coarse {
                    assert!(f64::abs(first - expected) < 0.005 * expected.abs());
                }
                coarse = Some(expected);
                // Even 100 pW of DC leakage throughout the 855 ps aperture
                // contributes less than 0.0001 fJ to this independent integral.
                assert!(
                    (measured - expected).abs() + 1e-19 < 0.01 * expected.abs(),
                    "{name} {edge} {measured} {expected}"
                );
            }
        }
    }
}
