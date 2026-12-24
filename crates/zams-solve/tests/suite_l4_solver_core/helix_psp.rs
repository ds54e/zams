//! Release scaling gate for a clock driver feeding 25,000 loaded PSP inverters.
//! Both worker counts start from the same accepted transient state, with TRAL off.
#![cfg(target_os = "linux")] // The peak memory gate uses Linux VmHWM.

#[path = "../support/archived_deck.rs"]
mod archived_deck;
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
use std::{fmt::Write, time::Instant};
use zams_solve::*;

fn clock_loads(stages: usize) -> String {
    let path = osdi_dir::osdi_dir().join("oracle/decks/psp103_1kmos_chain.sp");
    let src = archived_deck::read_deck(&path);
    let (head, devices) = src.split_once("Nmp0 ").unwrap();
    let (body, control) = devices.split_once(".control").unwrap();
    let (_, pmos) = body.lines().next().unwrap().split_once("n1 n0 ").unwrap();
    let nmos = body
        .lines()
        .find_map(|l| l.strip_prefix("Nmn0 n1 n0 "))
        .unwrap();
    let mut text = head.replace("100p 50p 50p", "2p 50p 50p");
    for i in 0..stages {
        writeln!(
            text,
            "Nmp{i} out{i} n0 {pmos}\nNmn{i} out{i} n0 {nmos}\nC{i} out{i} 0 5f"
        )
        .unwrap();
    }
    text.push_str(".control");
    text.push_str(&control.replace("tran 20p 45n", "tran 2p 22p"));
    text
}

fn klu_fill(src: &str) -> usize {
    let (body, commands) = src.split_once(".control").unwrap();
    let model = commands
        .lines()
        .find_map(|l| l.strip_prefix("pre_osdi "))
        .unwrap()
        .trim_matches('"');
    let input = std::env::temp_dir().join(format!("helix-psp-{}.sp", std::process::id()));
    let body = body.replace(".option ", ".option klu ");
    let deck = format!(
        "{body}.control\nset num_threads=1\npre_osdi {model}\nsave v(n0) v(out0)\n\
         tran 2p 22p\nrusage all\nquit\n.endc\n.end\n"
    );
    std::fs::write(&input, deck).unwrap();
    let result = std::process::Command::new(osdi_dir::osdi_dir().join("local/bin/ngspice"))
        .env("OMP_NUM_THREADS", "1")
        .arg("-b")
        .arg(&input)
        .output()
        .unwrap();
    std::fs::remove_file(input).unwrap();
    let log = String::from_utf8_lossy(&result.stdout);
    assert!(
        result.status.success()
            && log.contains("Using KLU as Direct Linear Solver")
            && log.contains("No. of Data Rows")
            && !String::from_utf8_lossy(&result.stderr).contains("aborted")
    );
    log.lines()
        .find_map(|l| l.strip_prefix("Circuit total non-zeroes = "))
        .unwrap()
        .trim()
        .parse()
        .unwrap()
}

#[test]
#[ignore = "release throughput and memory gate requiring the archived PSP103 model"]
fn all_active_50k() {
    let src = clock_loads(25_000);
    let klu = klu_fill(&src);
    let deck = parse_spice_str(&src, Some(&osdi_dir::osdi_dir().join("oracle/decks"))).unwrap();
    let config = Config {
        initial_step: 2e-12,
        max_step: 2e-12,
        adaptive: false,
        tral: None,
        ..deck.transient_config().unwrap()
    };
    let circuit = unsafe { deck.build_circuit() }.unwrap();
    let mut sim = Simulator::new(circuit, config, vec![], true).unwrap();
    sim.step(2e-12).unwrap();
    let mark = sim.snapshot().unwrap();
    let mut reference = None;
    let mut times = [Vec::new(), Vec::new()];
    for workers in [1, 20, 20, 1, 1, 20] {
        sim.restore(&mark).unwrap();
        sim.circuit.set_osdi_workers(workers);
        let before = sim.circuit.newton_timing();
        let devices_before = sim.tral_stats();
        let now = Instant::now();
        while sim.time < 22e-12 {
            sim.step(22e-12).unwrap();
        }
        let wall = now.elapsed().as_secs_f64();
        let after = sim.circuit.newton_timing();
        let devices_after = sim.tral_stats();
        let passes = after.osdi_newton_evals - before.osdi_newton_evals
            + (after.osdi_residual_evals - before.osdi_residual_evals);
        assert!(passes > 0);
        assert_eq!(
            devices_after.active_evals - devices_before.active_evals,
            passes * 50_000
        );
        assert_eq!(devices_after.latent_hits, devices_before.latent_hits);
        let image = (
            sim.trajectory_hash,
            sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        );
        if let Some(r) = &reference {
            assert_eq!(r, &image);
        } else {
            reference = Some(image);
        }
        let status = std::fs::read_to_string("/proc/self/status").unwrap();
        let peak = status
            .lines()
            .find_map(|l| l.strip_prefix("VmHWM:"))
            .unwrap()
            .split_whitespace()
            .next()
            .unwrap()
            .parse::<usize>()
            .unwrap();
        let m = sim.stats.last_linear;
        // ngspice reports lnz + unz, including both diagonals and excluding
        // its separate off-diagonal BTF matrix.
        let factor_entries = m.factor_nnz + sim.x.len() - m.off_block_nnz;
        let assembly = after.osdi_eval_time - before.osdi_eval_time;
        let lu = after.lu_factor_time - before.lu_factor_time + after.lu_refactor_time
            - before.lu_refactor_time;
        let solve = after.lu_solve_time - before.lu_solve_time;
        let iterations = after.newton_iters_total() - before.newton_iters_total();
        println!("50000 MOS {workers}T wall={wall:.6}s eval_scatter={assembly:?} lu={lu:?} solve={solve:?} iterations={iterations} factor_entries={factor_entries} klu={klu} peak={peak} KiB hash={:016x}",sim.trajectory_hash);
        assert!(peak <= 8 * 1024 * 1024);
        assert!(factor_entries as f64 <= 1.15 * klu as f64);
        times[usize::from(workers > 1)].push(wall);
    }
    let [serial, parallel] = times.map(|mut t| {
        t.sort_by(f64::total_cmp);
        t[1]
    });
    println!(
        "50k MOS 1T {serial:.6}s 20T {parallel:.6}s median speedup {:.3}x",
        serial / parallel
    );
    assert!(serial >= 6. * parallel);
}
