//! Live independent oracle. ngspice uses physical delay lines and a coupled
//! RC junction. The in-tree solver receives only samples of its S-matrix.
#[path = "support/archived_deck.rs"]
mod archived_deck;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;
use std::{f64::consts::TAU, fmt::Write, fs, path::Path, process::Command, sync::Arc};
use zams_solve::{passive::PassiveModel, Complex64 as C, *};

const STOP: f64 = 229e-12;
const Z: f64 = 50.;
const CAP: f64 = 24e-15;
const COUPLING: f64 = 6000.;
fn delay(i: usize) -> f64 {
    (2.8 + 0.12 * i as f64) * 1e-12
}
fn response(n: usize, f: f64) -> Vec<C> {
    let lanes = n / 2;
    // Kirchhoff at the line junctions, decomposed into the uniform lane
    // voltage and its orthogonal complement for the resistor mesh.
    let common = C::new(1., 0.) / C::new(1., TAU * f * Z * CAP * 0.5);
    let diff = C::new(1., 0.)
        / C::new(
            1. + 0.5 * Z * lanes as f64 / COUPLING,
            TAU * f * Z * CAP * 0.5,
        );
    (0..n * n)
        .map(|k| {
            let (i, j) = (k / n, k % n);
            let h = (common - diff) * (1. / lanes as f64) + diff * f64::from(i / 2 == j / 2)
                - C::new(f64::from(i == j), 0.);
            let (s, c) = (-TAU * f * (delay(i) + delay(j))).sin_cos();
            h * C::new(c, s)
        })
        .collect()
}
fn deck(n: usize) -> String {
    let base = archived_deck::read_deck(
        &osdi_dir::osdi_dir().join("oracle/decks/psp103_inv_tran_0p5ps.sp"),
    );
    let mut src=String::from("PSP103 32 Gb/s Tx Rx\n.option temp=27 tnom=27 reltol=0.0001 abstol=1e-12 vntol=1e-6 method=trap\n");
    writeln!(
        src,
        "{}\nVdd vdd 0 1.2",
        base.lines().find(|s| s.starts_with(".include")).unwrap()
    )
    .unwrap();
    let p = base
        .lines()
        .find_map(|s| s.strip_prefix("Nmp out in "))
        .unwrap();
    let m = base
        .lines()
        .find_map(|s| s.strip_prefix("Nmn out in "))
        .unwrap();
    for l in 0..n / 2 {
        // Stagger launches so other lanes excite both differential and
        // common junction modes during the victim threshold crossings.
        let launch = 8. + (l % 4) as f64 * 1.7;
        writeln!(
            src,
            "Vin{l} in{l} 0 PULSE(0 1.2 {launch}p 2p 2p 29.25p 62.5p)"
        )
        .unwrap();
        for (name, drain, gate) in [
            ("t", format!("tx{l}"), format!("in{l}")),
            ("r", format!("out{l}"), format!("p{}", 2 * l + 1)),
        ] {
            // Parallel unit inverters provide a line driver for the 50-ohm channel.
            let mult = if name == "t" { "mult=32" } else { "mult=1" };
            let p = p.replace("mult=1.000000000000000e+00", mult);
            let m = m.replace("mult=1.000000000000000e+00", mult);
            writeln!(
                src,
                "Np{name}{l} {drain} {gate} {p}\nNn{name}{l} {drain} {gate} {m}"
            )
            .unwrap();
        }
        writeln!(src, "Rs{l} tx{l} p{} 30\nCout{l} out{l} 0 1f", 2 * l).unwrap();
    }
    src
}
fn controls(data: Option<&Path>, n: usize) -> String {
    let osdi = osdi_dir::osdi_dir().join("osdi/psp103.osdi");
    let mut s = format!(
        ".control\npre_osdi {}\nset wr_singlescale\nset numdgt=16\ntran 0.05p 229p 0 0.05p\n",
        osdi.display()
    );
    if let Some(file) = data {
        write!(s, "wrdata {}", file.display()).unwrap();
        for l in 0..n / 2 {
            write!(s, " v(tx{l}) v(out{l})").unwrap();
        }
        s.push('\n');
    }
    s.push_str("quit\n.endc\n.end\n");
    s
}
type Edges = Vec<Vec<(bool, f64)>>;
fn observe(edges: &mut Edges, t: f64, u: &[f64], next: f64, v: &[f64]) {
    for ((list, &a), &b) in edges.iter_mut().zip(u).zip(v) {
        assert!(
            b.is_finite() && b.abs() < 2.4,
            "unbounded rail voltage at {next}: {b}"
        );
        if (a >= 0.6) != (b >= 0.6) {
            list.push((b > a, t + (next - t) * (0.6 - a) / (b - a)));
        }
    }
}
fn oracle(n: usize, dir: &Path) -> Edges {
    let mut s = deck(n);
    for i in 0..n {
        writeln!(
            s,
            "T{i} p{i} 0 center{} 0 Z0={Z} TD={:.16e}",
            i / 2,
            delay(i)
        )
        .unwrap();
    }
    for i in 0..n / 2 {
        writeln!(s, "C{i} center{i} 0 {CAP:.16e}").unwrap();
        for j in 0..i {
            writeln!(s, "Rc{i}_{j} center{i} center{j} {COUPLING}").unwrap();
        }
    }
    let data = dir.join("ngspice.dat");
    s += &controls(Some(&data), n);
    let net = dir.join("oracle.sp");
    fs::write(&net, s).unwrap();
    let run = Command::new(osdi_dir::osdi_dir().join("local/bin/ngspice"))
        .arg("-b")
        .arg(net)
        .current_dir(dir)
        .output()
        .unwrap();
    assert!(
        run.status.success() && data.is_file(),
        "{} {}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
    let mut edges = vec![vec![]; n];
    let text = fs::read_to_string(data).unwrap();
    let mut previous: Option<Vec<f64>> = None;
    for line in text.lines() {
        let row: Vec<f64> = line
            .split_whitespace()
            .map(|w| w.parse().unwrap())
            .collect();
        assert_eq!(row.len(), n + 1);
        if let Some(p) = previous {
            observe(&mut edges, p[0], &p[1..], row[0], &row[1..]);
        }
        previous = Some(row);
    }
    assert!(previous.unwrap()[0] >= STOP * 0.999999);
    edges
}
fn run(n: usize, workers: usize, model: Arc<PassiveModel>) -> Result<(Edges, u64)> {
    let src = deck(n) + &controls(None, n);
    let d = parse_spice_str(&src, None)?;
    // Only the archived, locally installed IHP PSP103 descriptor is loaded.
    let mut b = unsafe { d.circuit_builder() }?;
    let ports: Vec<_> = (0..n).map(|i| b.node(&format!("p{i}"))).collect();
    let channel = b.passive_channel(&ports, Z, model)?;
    let nodes: Vec<_> = (0..n / 2)
        .flat_map(|l| [b.node(&format!("tx{l}")), b.node(&format!("out{l}"))])
        .collect();
    let mut s = Simulator::new(
        b.build()?,
        Config {
            method: Method::SpiceTrap,
            osdi_workers: workers,
            adaptive: true,
            initial_step: 0.05e-12,
            max_step: 0.05e-12,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let mut edges = vec![vec![]; n];
    while s.time < STOP {
        let (step, _) = s
            .step(STOP)
            .unwrap_or_else(|e| panic!("{n} ports, {workers} workers, t={:.16e}: {e}", s.time));
        let energy = s.passive_channel_energy(channel);
        assert!(
            energy >= -1e-22,
            "{n}-port energy {energy:e} J at {}",
            s.time
        );
        let u: Vec<_> = nodes.iter().map(|p| step.first[p.0]).collect();
        let v: Vec<_> = nodes.iter().map(|p| step.last[p.0]).collect();
        observe(&mut edges, step.start, &u, step.end, &v);
    }
    Ok((edges, s.trajectory_hash))
}
fn fit_channel(n: usize) -> Result<PassiveModel> {
    let hz: Vec<_> = (0..513).map(|i| i as f64 * 8e9).collect();
    let data: Vec<_> = hz.iter().flat_map(|&f| response(n, f)).collect();
    PassiveModel::fit(n, &hz, &data, if n == 2 { 1 } else { 2 }, None)
}

#[test]
fn coupled_rc_channel_delays_and_held_out_response() -> Result<()> {
    for n in [2, 16] {
        let model = fit_channel(n)?;
        for (i, &tau) in model.delays().iter().enumerate() {
            assert!((tau - delay(i)).abs() < 0.02e-12, "port {i} delay {tau:e}");
        }
        let fit_error = (0..64)
            .flat_map(|k| {
                let f = (k as f64 + 0.43) * 1e9;
                model
                    .scattering(f)
                    .into_iter()
                    .zip(response(n, f))
                    .map(|(a, b)| (a - b).abs())
            })
            .fold(0., f64::max);
        assert!(fit_error < 1e-4, "held-out S-matrix error {fit_error:e}");
        eprintln!(
            "{n}-port 0..64 GHz held-out S fit error {fit_error:e}, scale {}",
            model.passivity_scale()
        );
    }
    Ok(())
}

#[test]
#[ignore = "requires third_party/osdi PSP103 model and ngspice"]
fn tx_rx_32g_crossings_and_worker_replay() -> Result<()> {
    for n in [2, 16] {
        let model = Arc::new(fit_channel(n)?);
        let dir = std::env::temp_dir().join(format!("xezim-g2-psp-{}-{n}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let reference = oracle(n, &dir);
        fs::remove_dir_all(dir).unwrap();
        let (actual, hash) = run(n, 1, model.clone())?;
        let (parallel, hash20) = run(n, 20, model)?;
        assert_eq!(hash, hash20);
        assert_eq!(actual, parallel);
        let mut worst: f64 = 0.;
        let mut count = 0;
        for (a, r) in actual.iter().zip(reference) {
            assert!(a.len() >= 3, "actual {a:?}, reference {r:?}");
            assert_eq!(a.len(), r.len(), "actual {a:?}, oracle {r:?}");
            for (&(rise, t), (expected, time)) in a.iter().zip(r) {
                assert_eq!(rise, expected);
                worst = worst.max((t - time).abs());
                count += 1;
            }
        }
        eprintln!("{n}-port 32 Gb/s PSP103: {count} crossings, worst {:.5} ps, 1/20-worker trajectory {hash:016x}",worst*1e12);
        assert!(worst <= 0.5e-12);
    }
    Ok(())
}
