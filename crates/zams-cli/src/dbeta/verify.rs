//! Each holdout die uses the same 122 independent shifts for all four decisions.
use super::{parallel, WitnessDeck, DIMS, SIGNS, STOP, STROBES};
use crate::{analysis::standard_normal, ng_readouts, Result, Scratch};
use std::{fmt::Write as _, fs, io::Read, path::Path};
use zams_solve::SpiceDeck;

const RUNS: usize = 2000;
const LABELS: [&str; 8] = [
    "early0", "early1", "early2", "early3", "settled0", "settled1", "settled2", "settled3",
];

pub(super) fn measurements(template: &mut WitnessDeck, deck: &SpiceDeck) -> Result<()> {
    let (step, _) = deck.tran.ok_or("sizing requires a transient analysis")?;
    let max_step = deck.transient_config()?.max_step;
    let mut analysis = format!("set numdgt=17\ntran {step:e} {STOP:e} 0 {max_step:e}\nif abs(time[length(time)-1] - {STOP:e}) < 1e-19\nlet latch = v(xafe.xcomp.qp) - v(xafe.xcomp.qn)\nlet output_diff = v(cmp_out) - v(cmp_outn)\n");
    for (i, at) in STROBES.into_iter().enumerate() {
        writeln!(analysis, "meas tran early{i} find latch at={at:e}")?;
        writeln!(
            analysis,
            "meas tran settled{i} find output_diff at={:e}",
            (18.8 + 20. * i as f64) * 1e-9
        )?;
    }
    analysis.push_str("end\nquit\n.endc\n.end\n");
    template.analysis = analysis;
    Ok(())
}

pub(super) fn holdout(
    binary: &Path,
    frozen: &WitnessDeck,
    workers: usize,
    seed: Option<u64>,
) -> Result<()> {
    let mut state = match seed {
        Some(s) => s,
        None => {
            let mut bytes = [0; 8];
            fs::File::open("/dev/urandom")?.read_exact(&mut bytes)?;
            u64::from_ne_bytes(bytes)
        }
    };
    eprintln!("ngspice-47 holdout seed={state} dies={RUNS}");
    let draws: Vec<[f64; DIMS]> = (0..RUNS)
        .map(|_| std::array::from_fn(|_| standard_normal(&mut state)))
        .collect();
    let results = parallel(RUNS, workers, |dies| {
        let dir = Scratch::new()?;
        let path = dir.0.join("die.sp");
        dies.map(|i| {
            fs::write(&path, frozen.render(&draws[i], 1.))?;
            ng_readouts(binary, &dir.0, &path, LABELS)
        })
        .collect()
    })?;
    check(&results)
}

fn check(results: &[[f64; 8]]) -> Result<()> {
    if results.len() != RUNS {
        return Err("incomplete ngspice holdout".into());
    }
    let mut failures = 0;
    for sample in results {
        if SIGNS
            .iter()
            .enumerate()
            .any(|(i, sign)| sample[i + 4] * sign < 0.6)
        {
            failures += 1;
        }
    }
    let mut worst = f64::INFINITY;
    for (i, sign) in SIGNS.into_iter().enumerate() {
        let mean = results.iter().map(|r| r[i]).sum::<f64>() / RUNS as f64;
        let sd =
            (results.iter().map(|r| (r[i] - mean).powi(2)).sum::<f64>() / (RUNS - 1) as f64).sqrt();
        let beta = mean * sign / sd;
        if !beta.is_finite() {
            return Err("degenerate holdout margin".into());
        }
        println!("decision={i} mean_v={mean:e} sd_v={sd:e} mc_margin_beta={beta:.6}");
        worst = worst.min(beta);
    }
    println!("ngspice-47 mc_runs={RUNS} failed_dies={failures} worst_mc_margin_beta={worst:.6}");
    if failures > 0 || worst < super::GOAL {
        return Err("blind verification missed the settled-bit or continuous-margin target".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn holdout_requires_every_settled_bit_and_every_continuous_margin() {
        let mut samples = vec![[0.; 8]; RUNS];
        for (j, sample) in samples.iter_mut().enumerate() {
            for (i, sign) in SIGNS.into_iter().enumerate() {
                sample[i] = sign * (0.01 + 0.001 * (j % 2) as f64);
                sample[i + 4] = sign * 1.2;
            }
        }
        assert!(check(&samples).is_ok());
        assert!(check(&samples[1..]).is_err());
        samples[0][7] = 1.2;
        assert!(check(&samples).is_err());
        samples[0][7] = -1.2;
        for (i, sample) in samples.iter_mut().enumerate() {
            sample[2] = 0.001 + 0.01 * (i % 2) as f64;
        }
        assert!(check(&samples).is_err());
    }
}
