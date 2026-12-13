//! One scalar and one Gaussian draw per deck. Match and MC are both fresh 1T processes.
use super::*;

const PROBE: &[&str] = &["--probe", "v(out)"];
const HB: &[&str] = &[
    "--probe",
    "v(out)",
    "--fund",
    "1k",
    "--harmonics",
    "3",
    "--harmonic",
    "1",
];
pub const SEED: &str = "8732";

struct Trial {
    analysis: &'static str,
    deck: &'static str,
    runs: usize,
    projection: &'static [&'static str],
    mc: &'static [&'static str],
    scalar: &'static str,
}

pub fn benchmark(work: &Work, report: &mut Report) {
    let trials = [
        Trial {
            analysis: "dc",
            deck: include_str!("dc.sp"),
            runs: 65536,
            projection: PROBE,
            mc: PROBE,
            scalar: "v(out)",
        },
        Trial {
            analysis: "ac",
            deck: include_str!("ac.sp"),
            runs: 65536,
            projection: PROBE,
            mc: PROBE,
            scalar: "v(out)",
        },
        Trial {
            analysis: "tran",
            deck: include_str!("tran.sp"),
            runs: 16384,
            projection: &[
                "--probe",
                "v(out)",
                "--threshold",
                ".3",
                "--direction",
                "rising",
            ],
            mc: &[],
            scalar: "crossing",
        },
        Trial {
            analysis: "stb",
            deck: include_str!("stb.sp"),
            runs: 8192,
            projection: &[],
            mc: &["--probe", "unity_gain_hz"],
            scalar: "unity_gain_hz",
        },
        Trial {
            analysis: "hb",
            deck: include_str!("hb.sp"),
            runs: 4096,
            projection: HB,
            mc: HB,
            scalar: "h1_mag",
        },
    ];
    for trial in trials {
        let name = format!("{}match", trial.analysis);
        let mut row = Row::new("*match", &name);
        row.input(trial.deck);
        let result = trial.measure(work, &mut row, report);
        report.record(row, result);
    }
}

impl Trial {
    fn measure(&self, work: &Work, row: &mut Row, report: &mut Report) -> Result<()> {
        fs::write(work.dir.join("match.sp"), self.deck)?;
        let common = ["--netlist", "match.sp", "--threads", "1"];
        let mut projection = work.cli(&[&row.name]);
        projection.args(common).args(self.projection);
        let mut mc = work.cli(&[
            "mc",
            "--analysis",
            self.analysis,
            "--variation",
            "mismatch",
            "--seed",
            SEED,
            "--runs",
            &self.runs.to_string(),
        ]);
        mc.args(common).args(self.mc);
        let mut fast = [0; 3];
        let mut slow = [0; 3];
        let mut previous = None;
        for i in 0..3 {
            let ((p, t), (m, u)) = if i == 1 {
                let m = run(&mut mc)?;
                (run(&mut projection)?, m)
            } else {
                (run(&mut projection)?, run(&mut mc)?)
            };
            fast[i] = t;
            slow[i] = u;
            let field = if matches!(self.analysis, "hb" | "ac") {
                "sigma_mag"
            } else {
                "sigma"
            };
            let prediction = stdout(p)?;
            let mut lines = prediction.lines();
            let col = lines
                .next()
                .and_then(|s| s.split(',').position(|c| c == field))
                .ok_or("missing sigma column")?;
            let first = lines.next().ok_or("missing projection")?;
            if self.analysis == "stb" && !first.starts_with("\"unity_gain_hz\",") {
                return Err("wrong STB metric".into());
            }
            let sigma = finite(first.split(',').nth(col).ok_or("missing sigma")?)?;
            let sampled = mc_sigma(&stdout(m)?, self.scalar, self.runs)?;
            if previous
                .replace((sigma, sampled))
                .is_some_and(|pair| pair != (sigma, sampled))
            {
                return Err("non-repeatable mismatch estimate".into());
            }
        }
        fast.sort_unstable();
        slow.sort_unstable();
        let (sigma, sampled) = previous.unwrap();
        row.metrics.extend([
            ("runs", self.runs as f64),
            ("sigma", sigma),
            ("mc_sigma", sampled),
        ]);
        report.time(&row.name, "naive MC", fast[1], slow[1]);
        if !passes(sigma, sampled, fast[1], slow[1]) {
            return Err("sigma error >5% or speedup <100x".into());
        }
        Ok(())
    }
}

pub fn passes(predicted: f64, observed: f64, fast: u128, slow: u128) -> bool {
    fast > 0
        && slow / fast >= 100
        && predicted > 0.
        && observed > 0.
        && (observed / predicted - 1.).abs() <= 0.05
}

fn mc_sigma(data: &str, field: &str, n: usize) -> Result<f64> {
    let mut lines = data.lines();
    let header = lines.next().ok_or("no MC output")?;
    let columns: Vec<_> = header.split(',').collect();
    if !header.starts_with("run,status,") || columns.last() != Some(&field) {
        return Err("wrong MC columns".into());
    }
    let (mut mean, mut sum) = (0., 0.);
    for i in 0..n {
        let fields: Vec<_> = lines.next().ok_or("truncated MC")?.split(',').collect();
        if fields.len() != columns.len() || fields[0].parse::<usize>()? != i || fields[1] != "ok" {
            return Err(format!("invalid MC run {i}").into());
        }
        let x = finite(fields.last().unwrap())?;
        let delta = x - mean;
        mean += delta / (i + 1) as f64;
        sum += delta * (x - mean);
    }
    let sigma = (sum / (n - 1) as f64).sqrt();
    if lines.next().is_some() || !sigma.is_finite() {
        return Err("invalid MC distribution".into());
    }
    Ok(sigma)
}

#[test]
fn rejects_missing_failed_or_nonfinite_trials() {
    let rows = "run,status,x\n0,ok,1\n1,ok,3\n";
    assert_eq!(mc_sigma(rows, "x", 2).unwrap(), 2f64.sqrt());
    for bad in [
        rows.replace("1,ok", "0,ok"),
        rows.replace("ok", "failed"),
        rows.replace('3', "NaN"),
        rows.replace("1,ok,3\n", ""),
    ] {
        assert!(mc_sigma(&bad, "x", 2).is_err());
    }
}
