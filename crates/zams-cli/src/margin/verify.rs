use super::WitnessDeck;
use crate::{analysis::standard_normal, ng_readout, Result, Scratch};
use std::{fs, path::Path, thread};

fn replay(binary: &Path, scratch: &Scratch, text: &str) -> Result<f64> {
    let path = scratch.0.join("margin.sp");
    fs::write(&path, text)?;
    ng_readout(binary, &scratch.0, &path, "margin_sample")
}

pub(super) fn bracket(nominal_sign: f64, pass: f64, fail: f64) -> Result<()> {
    if !(pass * nominal_sign > 0. && fail * nominal_sign < 0.) {
        return Err(format!("decision not bracketed: nominal sign {nominal_sign}, 0.95x {pass:e} V, 1.00x {fail:e} V").into());
    }
    Ok(())
}

pub(super) fn witnesses(
    binary: &Path,
    sign: f64,
    nominal: &str,
    pass: &str,
    fail: &str,
) -> Result<()> {
    let dir = Scratch::new()?;
    let clean = replay(binary, &dir, nominal)?;
    if clean * sign <= 0. {
        return Err(format!("ngspice nominal decision disagrees: {clean:e} V").into());
    }
    let pass = replay(binary, &dir, pass)?;
    let fail = replay(binary, &dir, fail)?;
    bracket(sign, pass, fail)?;
    println!("ngspice-47 nominal {clean:e} V, 0.95x pass {pass:e} V, 1.00x fail {fail:e} V");
    Ok(())
}

pub(super) fn monte_carlo(
    binary: &Path,
    deck: &WitnessDeck,
    sigma: f64,
    workers: usize,
) -> Result<()> {
    const RUNS: usize = 2000;
    let mut seed = 0;
    let draws: Vec<Vec<f64>> = (0..RUNS)
        .map(|_| {
            (0..deck.axes.len())
                .map(|_| standard_normal(&mut seed))
                .collect()
        })
        .collect();
    let values = thread::scope(|scope| -> Result<Vec<f64>> {
        let mut handles = vec![];
        for chunk in draws.chunks(RUNS.div_ceil(workers)) {
            handles.push(
                scope.spawn(move || -> std::result::Result<Vec<f64>, String> {
                    let dir = Scratch::new().map_err(|e| e.to_string())?;
                    chunk
                        .iter()
                        .map(|z| {
                            replay(binary, &dir, &deck.render(z, 1.)).map_err(|e| e.to_string())
                        })
                        .collect()
                }),
            );
        }
        let mut values = Vec::with_capacity(RUNS);
        for handle in handles {
            values.extend(handle.join().map_err(|_| "ngspice worker panicked")??);
        }
        Ok(values)
    })?;
    let mean = values.iter().sum::<f64>() / RUNS as f64;
    let ss = values.iter().map(|v| (v - mean).powi(2)).sum::<f64>();
    // Equal-tailed normal-population standard deviation interval:
    // (n-1)s² / sigma² ~ chi-squared(1999).
    let lo = (ss / 2124.811306037829).sqrt();
    let hi = (ss / 1876.977033091866).sqrt();
    println!(
        "ngspice-47 mc_runs={RUNS} seed=0 sample_sigma_v={:e} ci95_v=[{lo:e},{hi:e}]",
        (ss / 1999.).sqrt()
    );
    if !(lo..=hi).contains(&sigma) {
        return Err(format!("predicted sigma {sigma:e} V outside Monte Carlo 95% interval").into());
    }
    Ok(())
}
