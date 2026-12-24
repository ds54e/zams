use std::{process::Command, time::Instant};
use zams_solve::{linear::Backend, *};

fn mesh(n: usize, width: usize, workers: usize, spd: bool, method: Method) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    b.reserve_rc(n, 2 * n, n);
    let nodes: Vec<_> = (0..n).map(|i| b.node(&format!("n{i}"))).collect();
    for (i, &p) in nodes.iter().enumerate() {
        if i % width != 0 {
            b.resistor(p, nodes[i - 1], 1.);
        }
        if i >= width {
            b.resistor(p, nodes[i - width], 1.);
        }
        b.capacitor(p, GROUND, 1e-14);
    }
    b.voltage(GROUND, nodes[0], Source::Pwl(vec![(0., 0.), (1e-9, -1.)]));
    Simulator::new(
        b.build()?,
        Config {
            backend: Backend::Sparse,
            osdi_workers: workers,
            method,
            spd_ldlt: spd,
            uic: true,
            adaptive: false,
            initial_step: 1e-9,
            max_step: 1e-9,
            ..Default::default()
        },
        vec![],
        true,
    )
}

fn run(n: usize, w: usize, spd: bool) -> Result<()> {
    let now = Instant::now();
    let mut sim = mesh(
        n,
        if n >= 1_000_000 { 1000 } else { 500 },
        w,
        spd,
        Method::BackwardEuler,
    )?;
    let init = now.elapsed();
    let before = sim.circuit.sparse_calls();
    sim.advance(1e-9)?;
    let t = sim.circuit.newton_timing();
    let (hits, retries, h) = sim.circuit.ldlt_stats();
    eprintln!("n={n} w={w} spd={spd} init={init:?} total={:?} hits={hits} retries={retries} lu={:?} factor={:?} refactor={:?} solve={:?} histogram={h:?}",now.elapsed(),sim.circuit.sparse_calls(),t.lu_factor_time,t.lu_refactor_time,t.lu_solve_time);
    if spd {
        eprintln!("full MNA eta={:e}", sim.circuit.ldlt_max_error());
        assert!(sim.circuit.ldlt_max_error() <= 1e-11);
        assert!(hits > 0);
        assert_eq!(retries, 0);
        assert_eq!(before, sim.circuit.sparse_calls());
    }
    let peak = std::fs::read_to_string("/proc/self/status")
        .unwrap()
        .lines()
        .find(|l| l.starts_with("VmHWM:"))
        .unwrap()
        .split_whitespace()
        .nth(1)
        .unwrap()
        .parse::<usize>()
        .unwrap();
    println!(
        "result {} {} {} {}",
        (t.lu_factor_time + t.lu_refactor_time + t.lu_solve_time).as_nanos(),
        peak,
        sim.x[n],
        sim.x[1]
    );
    Ok(())
}

fn child(test: &str, n: usize, w: usize, spd: bool) -> [f64; 4] {
    let out = Command::new(std::env::current_exe().unwrap())
        .args(["--exact", test, "--nocapture", "--include-ignored"])
        .env("M36_CASE", format!("{n} {w} {spd}"))
        .output()
        .unwrap();
    eprintln!("{}", String::from_utf8_lossy(&out.stderr));
    assert!(out.status.success(), "{:?}", out.status);
    let stdout = String::from_utf8(out.stdout).unwrap();
    let line = stdout
        .lines()
        .find_map(|l| l.strip_prefix("result "))
        .unwrap();
    eprintln!("{line}");
    line.split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect::<Vec<_>>()
        .try_into()
        .unwrap()
}
fn run_child() -> bool {
    let Ok(args) = std::env::var("M36_CASE") else {
        return false;
    };
    let mut fields = args.split_whitespace();
    run(
        fields.next().unwrap().parse().unwrap(),
        fields.next().unwrap().parse().unwrap(),
        fields.next().unwrap().parse().unwrap(),
    )
    .unwrap();
    true
}

#[test]
#[cfg(target_os = "linux")]
fn pdn_1m_5m_uic() {
    if run_child() {
        return;
    }
    for n in [1_000_000, 5_000_000] {
        if n > 1_000_000 && std::env::var_os("M36_LARGE").is_none() {
            continue;
        }
        assert!(
            child(std::thread::current().name().unwrap(), n, 1, true)[1] <= 32. * 1024. * 1024.
        );
    }
}

#[test]
#[cfg(target_os = "linux")]
#[ignore = "interleaved release performance gate"]
fn rc_mesh_ldlt_ab_speedup() {
    if run_child() {
        return;
    }
    let mut pass = true;
    for w in [1, 20] {
        let mut trials = [vec![], vec![]];
        for i in 0..3 {
            for mode in [i % 2, 1 - i % 2] {
                trials[mode].push(child(
                    std::thread::current().name().unwrap(),
                    200_000,
                    w,
                    mode == 1,
                ));
            }
        }
        let [lu, spd] = trials.each_mut().map(|runs| {
            runs.sort_by(|a, b| a[0].total_cmp(&b[0]));
            runs[1]
        });
        let speedup = lu[0] / spd[0];
        let saving = 1. - spd[1] / lu[1];
        eprintln!("{w}T speedup={speedup} RSS reduction={saving}");
        assert!((lu[3] - spd[3]).abs() < 0.005);
        pass &= speedup >= 1.7 && saving >= 0.3;
    }
    assert!(pass);
}

#[test]
fn ldl_zero_ulp_1_to_20() -> Result<()> {
    let mut reference = None;
    for w in 1..=20 {
        let make = || mesh(64, 8, w, true, Method::Trapezoidal);
        let mut s = make()?;
        s.config.adaptive = true;
        s.config.atol = 1e-7;
        s.config.rtol = 1e-4;
        let mut trace = Vec::new();
        let mut uninterrupted = None::<Simulator>;
        for i in 0..10 {
            s.step(1e-9)?;
            if let Some(original) = &mut uninterrupted {
                original.step(1e-9)?;
                assert_eq!(original.time.to_bits(), s.time.to_bits());
                assert!(original
                    .x
                    .iter()
                    .zip(s.x.iter())
                    .all(|(a, b)| a.to_bits() == b.to_bits()));
            }
            trace.push((
                s.time.to_bits(),
                s.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                s.circuit.ldlt_stats(),
                s.stats.rejected,
                s.circuit.sparse_calls(),
            ));
            if i == 4 {
                assert!(s.stats.rejected > 0);
                assert!(s.circuit.ldlt_stats().0 > 0);
                let cp = s.checkpoint(b"m36")?;
                let mut restored = make()?;
                restored.config = s.config.clone();
                restored.resume(&cp)?;
                let mut incompatible = make()?;
                incompatible.config = s.config.clone();
                incompatible.config.spd_ldlt = false;
                assert!(incompatible.resume(&cp).is_err());
                uninterrupted = Some(s);
                s = restored;
            }
        }
        let mut durations = trace
            .windows(2)
            .map(|p| f64::from_bits(p[1].0) - f64::from_bits(p[0].0));
        let first = durations.next().unwrap();
        assert!(durations.any(|h| h != first));
        assert_eq!(&trace, reference.get_or_insert_with(|| trace.clone()));
    }
    Ok(())
}

#[test]
fn spd_reject_matches_lu() -> Result<()> {
    // A floating zero-volt boundary short is a KVL, never a grounded rail.
    let solve = |spd_ldlt| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        let z = b.node("z");
        b.voltage(a, z, Source::Dc(0.));
        b.current(GROUND, a, Source::Dc(1.));
        b.resistor(z, GROUND, 1.);
        b.capacitor(z, GROUND, 1e-9);
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                spd_ldlt,
                uic: true,
                adaptive: false,
                backend: Backend::Sparse,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.advance(1e-12)?;
        assert_eq!(sim.circuit.ldlt_stats().0, 0);
        Ok(sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
    };
    assert_eq!(solve(true)?, solve(false)?);
    Ok(())
}

#[test]
fn packed_spice_ground_matches_unpacked_pins() -> Result<()> {
    use std::fmt::Write;

    for formal in [false, true] {
        let make = |grouped: bool| -> Result<_> {
            let mut text = format!(
                "V1 in 0 1\n.subckt cell in out{}\n",
                if formal { " gnd" } else { "" }
            );
            let mut device = |name: &str, a: &str, b: &str, value: &str| {
                // Parenthesized pins force ordinary parsing, including in
                // point_flat, which otherwise reads the same packed columns.
                if grouped {
                    writeln!(text, "{name} ({a} {b}) {value}").unwrap();
                } else {
                    writeln!(text, "{name} {a} {b} {value}").unwrap();
                }
            };
            device("Rin", "in", "n0", "1");
            for i in 0..300 {
                device(
                    &format!("R{i}"),
                    &format!("n{i}"),
                    &format!("n{}", i + 1),
                    "1",
                );
            }
            device("Rg", "n150", "gnd", "10");
            device("Rback", "GND", "n200", "100");
            device("Cg", "n250", "gnd", "2.4p");
            device("Cback", "GND", "out", "3p");
            device("Rout", "n300", "out", "1");
            writeln!(
                text,
                ".ends\nX1 in b{} cell\nRload b 0 1k",
                if formal { " in" } else { "" }
            )
            .unwrap();
            let template = SpiceTemplate::from_lines(
                text.lines()
                    .map(|line| SpiceLine {
                        text: line.into(),
                        source: None,
                    })
                    .collect(),
            )?;
            let deck = if grouped {
                template.point_flat(0)?
            } else {
                template.point(0)?
            };
            // Only independent sources and literal R/C cards are present.
            let circuit = unsafe { deck.build_circuit()? };
            assert!(circuit.node("x1.gnd").is_none());
            let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
            let dc = circuit.dc(0., &Backend::Sparse)?;
            let voltage = dc[circuit.node("b").unwrap().0];
            assert!((0.01..0.1).contains(&voltage), "{voltage}");
            let mut sim = Simulator::new(
                circuit,
                Config {
                    backend: Backend::Sparse,
                    uic: true,
                    adaptive: false,
                    initial_step: 1e-10,
                    max_step: 1e-10,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            let mut trace = vec![bits(&dc)];
            for _ in 0..4 {
                sim.step(1e-9)?;
                trace.push(bits(&sim.x));
            }
            Ok(trace)
        };
        assert_eq!(make(false)?, make(true)?, "formal gnd = {formal}");
    }
    Ok(())
}

#[test]
fn ldl_parallel_residual_zero_ulp_40k() -> Result<()> {
    let mut reference = None;
    for workers in [1, 8, 20] {
        let mut sim = mesh(40_000, 200, workers, true, Method::BackwardEuler)?;
        let before = sim.circuit.sparse_calls();
        sim.advance(1e-9)?;
        let (hits, retries, _) = sim.circuit.ldlt_stats();
        assert!(hits > 0);
        assert_eq!(retries, 0);
        assert_eq!(sim.circuit.sparse_calls(), before);
        let trace = (
            sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            sim.circuit.ldlt_max_error().to_bits(),
        );
        assert_eq!(
            &trace,
            reference.get_or_insert_with(|| trace.clone()),
            "{workers} workers"
        );
    }
    Ok(())
}
