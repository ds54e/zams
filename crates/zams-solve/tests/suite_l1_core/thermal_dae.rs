//! Five-terminal self-heating transient against a live ngspice-47 reference.
#[allow(unused_imports)]
use crate::osdi_dir;
#[allow(unused_imports)]
use crate::psp103t;

use std::{fs, process::Command};
use zams_solve::{parse_spice_str, Quadratic, Simulator};

#[test]
#[ignore = "requires third_party/osdi PSP103T model and ngspice-47"]
fn psp103t_self_heating_waveform() -> Result<(), Box<dyn std::error::Error>> {
    let root = zams_api::clean_canonicalize(&osdi_dir::osdi_dir())?;
    let library = psp103t::library()?;
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("thermal-dae-{}", std::process::id()));
    fs::create_dir_all(&dir)?;
    let source = |step, reltol| {
        format!(
            "PSP103T common-source heating and cooldown
.model mos PSP103TVA type=1 rtho=1e4 ctho=1e-13
Vdd vdd 0 1.2
Rload vdd out 2k
Cload out 0 50f
Vgate g 0 PULSE(0 1.2 1n 100p 100p 4n 20n)
N1 out g 0 0 theta mos w=1u l=130n
.option method=trap reltol={reltol}
.tran {step} 10n 0 {step}
.control
pre_osdi {}
",
            library.display()
        )
    };
    let oracle = source("0.5p", "1e-6")
        + "set wr_singlescale\nset numdgt=17\nrun\nwrdata wave.dat v(out) v(theta)\nquit\n.endc\n.end\n";
    fs::write(dir.join("reference.sp"), oracle)?;
    let run = Command::new(root.join("local/bin/ngspice"))
        .args(["-b", "reference.sp"])
        .current_dir(&dir)
        .output()?;
    let log = String::from_utf8_lossy(&run.stdout);
    assert!(
        run.status.success() && log.contains("ngspice-47"),
        "{log}\n{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let data = fs::read_to_string(dir.join("wave.dat"))?;
    let reference: Vec<[f64; 3]> = data
        .lines()
        .map(|line| {
            let v: Vec<f64> = line
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            assert!(v.iter().all(|x| x.is_finite()));
            v.try_into().unwrap()
        })
        .collect();
    let deck = parse_spice_str(&(source("2p", "1e-4") + ".endc\n.end\n"), None)?;
    let (_, stop) = deck.tran.unwrap();
    assert_eq!(reference.first().unwrap()[0], 0.);
    assert_eq!(reference.last().unwrap()[0], stop);
    assert!(reference.windows(2).all(|p| p[0][0] < p[1][0]));
    let peak = reference.iter().map(|v| v[2]).fold(0., f64::max);
    assert!(peak > 1. && reference.last().unwrap()[2] < 0.1 * peak);
    assert!(reference.iter().any(|v| v[1] < 0.3));

    let mut sim = Simulator::new(
        unsafe { deck.build_circuit()? },
        deck.transient_config()?,
        vec![],
        true,
    )?;
    let probes = ["out", "theta"].map(|name| sim.circuit.node(name).unwrap());
    let mut segment = 0;
    let mut worst = [0.0_f64; 2];
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        let mut left = step.start;
        while left < step.end {
            let [a, b] = [reference[segment], reference[segment + 1]];
            let right = step.end.min(b[0]);
            for (i, &node) in probes.iter().enumerate() {
                let difference = |u: f64| {
                    let t = left + u * (right - left);
                    let v = a[i + 1] + (b[i + 1] - a[i + 1]) * ((t - a[0]) / (b[0] - a[0]));
                    step.node_at(node, (t - step.start) / (step.end - step.start)) - v
                };
                // On each overlap, dense output minus the linear oracle is
                // quadratic. Its absolute maximum is at an endpoint or the vertex.
                let (d0, dm, d1) = (difference(0.), difference(0.5), difference(1.));
                let error = Quadratic::through(d0, dm, d1, 0.5);
                assert!([d0, dm, d1].iter().all(|v| v.is_finite()));
                worst[i] = worst[i].max(d0.abs()).max(d1.abs());
                if error.a != 0. {
                    let vertex = -error.b / (2. * error.a);
                    if (0. ..1.).contains(&vertex) {
                        worst[i] = worst[i].max(difference(vertex).abs());
                    }
                }
            }
            if right == b[0] {
                segment += 1;
            }
            left = right;
        }
    }
    assert_eq!(segment, reference.len() - 1);
    eprintln!(
        "Full waveform max errors: drain {:.6} mV, temperature rise {:.6} mK",
        1e3 * worst[0],
        1e3 * worst[1]
    );
    assert!(worst[0] <= 1.5e-3 && worst[1] <= 1.5e-3);
    Ok(())
}
