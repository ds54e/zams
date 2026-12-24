//! Exact binomial tails for the group-sequential joint yield test.
use super::super::mc::summary::Limit;
use super::*;
use crate::{spectre::statistics::normal::survival, Exit};
use zams_solve::high_sigma::beta;

pub(super) struct Rule {
    target: f64,
    alpha: f64,
    max: u64,
}

pub(super) fn parse(flags: &Flags, high: bool, specs: &[String], max: u64) -> Result<Option<Rule>> {
    if !flags.contains_key("--auto-stop") {
        if flags.contains_key("--min-yield") || flags.contains_key("--alpha") {
            return Err("--min-yield and --alpha require --auto-stop".into());
        }
        return Ok(None);
    }
    if high || specs.is_empty() {
        return Err(crate::Exit::Usage
            .error("--auto-stop requires --spec and excludes --high-sigma and --scaled-sigma"));
    }
    let probability = |key: &str, s: &str| {
        s.parse::<f64>()
            .ok()
            .filter(|&v| v > 0. && v < 1.)
            .ok_or_else(|| Exit::Usage.error(format!("{key} must be between zero and one")))
    };
    Ok(Some(Rule {
        max,
        target: probability("--min-yield", super::super::required(flags, "--min-yield")?)?,
        alpha: probability(
            "--alpha",
            flags.get("--alpha").map_or("0.05", String::as_str),
        )?,
    }))
}

// Log factorial via Stirling's series with the small integers summed directly.
fn log_fact(n: u64) -> f64 {
    if n < 16 {
        return (2..=n).map(|k| (k as f64).ln()).sum();
    }
    let x = n as f64;
    let u = 1. / (x * x);
    (x + 0.5) * x.ln() - x
        + 0.5 * std::f64::consts::TAU.ln()
        + (1. / 12. + u * (-1. / 360. + u * (1. / 1260. - u / 1680.))) / x
}

// P(X >= k) for X ~ Binomial(n,p). Sum away from the mode to avoid
// cancellation and scale to the first term for very small look budgets.
fn tail(n: u64, k: u64, p: f64) -> f64 {
    if k == 0 {
        return 1.;
    }
    if k > n || p == 0. {
        return 0.;
    }
    if p == 1. {
        return 1.;
    }
    if k as f64 <= n as f64 * p {
        return 1. - tail(n, n - k + 1, 1. - p);
    }
    let log = log_fact(n) - log_fact(k) - log_fact(n - k)
        + k as f64 * p.ln()
        + (n - k) as f64 * (-p).ln_1p();
    let (mut sum, mut term) = (1., 1.);
    for i in k..n {
        term *= (n - i) as f64 / (i + 1) as f64 * p / (1. - p);
        sum += term;
        if term <= sum * f64::EPSILON {
            break;
        }
    }
    log.exp() * sum
}

pub(super) fn interval(n: u64, passed: u64, unknown: u64, alpha: f64) -> [f64; 2] {
    let lower = |k| {
        if k == 0 || alpha == 0. {
            return 0.;
        }
        // Positive IEEE words are monotone. Bisecting their integer
        // range also resolves endpoints far below 2^-64 at early looks.
        let (mut lo, mut hi) = (0, 1_f64.to_bits());
        while hi - lo > 1 {
            let mid = (lo + hi) / 2;
            if tail(n, k, f64::from_bits(mid)) < alpha * 0.5 {
                lo = mid
            } else {
                hi = mid
            }
        }
        f64::from_bits(lo)
    };
    [lower(passed), 1. - lower(n - passed - unknown)]
}

struct Look {
    n: u64,
    alpha: f64,
    pass_count: u64,
    fail_count: u64,
}
impl Rule {
    pub fn lock(&self, settings: &mut BTreeMap<String, String>, specs: &[String], points: usize) {
        settings.insert("method".into(), "lan_demets_obf_cp_doubling_64".into());
        settings.insert("alpha".into(), self.alpha.to_string());
        settings.insert("min_yield".into(), self.target.to_string());
        settings.insert("runs".into(), self.max.to_string());
        settings.insert("points".into(), points.to_string());
        settings.insert("specs".into(), format!("{specs:?}"));
    }
    fn looks(&self, points: usize) -> Vec<Look> {
        let budget = self.alpha / points as f64;
        let z = beta(budget * 0.5);
        let mut previous = 0.;
        let mut n = 64.min(self.max);
        let mut looks = vec![];
        loop {
            let spent = if n == self.max {
                budget
            } else {
                2. * survival(z * (self.max as f64 / n as f64).sqrt())
            };
            let alpha = (spent - previous).max(0.);
            let threshold = |p| {
                let (mut lo, mut hi) = (0, n + 1);
                while hi - lo > 1 {
                    let mid = (lo + hi) / 2;
                    if tail(n, mid, p) < alpha * 0.5 {
                        hi = mid
                    } else {
                        lo = mid
                    }
                }
                hi
            };
            looks.push(Look {
                n,
                alpha,
                pass_count: threshold(self.target),
                fail_count: threshold(1. - self.target),
            });
            if n == self.max {
                return looks;
            }
            previous = spent;
            n = (2 * n).min(self.max);
        }
    }

    pub fn run(
        &self,
        ledger: &mut Campaign,
        points: &[Point],
        metrics: &[String],
        threads: usize,
        limits: &[Limit],
    ) -> Result<(u64, String)> {
        let mut decisions = vec![None; points.len()];
        let mut stop = 0;
        for look in self.looks(points.len()) {
            let n = look.n;
            solve(ledger, points, metrics, n, threads, stop == 0)?;
            stop = n;
            let mut counts = vec![(0, 0); points.len()];
            for row in ledger.reader().collect_ordered() {
                if row.trial_index >= n {
                    continue;
                }
                let trial = row.trial;
                let (passes, failures) = &mut counts[row.point_index as usize];
                if trial.status != TrialStatus::Ok {
                    continue;
                }
                let mut unknown = false;
                let mut fail = false;
                for l in limits {
                    if !f64::from_bits(trial.metric_bits[l.axis().0]).is_finite() {
                        unknown = true
                    } else if !l.passes(&trial.metric_bits) {
                        fail = true
                    }
                }
                *passes += u64::from(!fail && !unknown);
                *failures += u64::from(fail);
            }
            for (index, (decision, (passed, failed))) in
                decisions.iter_mut().zip(counts).enumerate()
            {
                if decision.is_some() {
                    continue;
                }
                let verdict = if passed >= look.pass_count {
                    Exit::Ok
                } else if failed >= look.fail_count {
                    Exit::Fail
                } else if n == self.max {
                    Exit::Inconclusive
                } else {
                    continue;
                };
                let unknown = n - passed - failed;
                let [lo, hi] = interval(n, passed, unknown, look.alpha);
                let mut check =
                    crate::outcome::Check::new(format!("yield point {}", index), "yield", verdict);
                check.min = Some(self.target);
                check.value = Some(passed as f64 / n as f64);
                crate::outcome::check(check);
                *decision = Some(format!(
                    r#"{{"n":{n},"alpha":{},"passed":{passed},"failed":{failed},"unresolved":{unknown},"ci_lo":{lo},"ci_hi":{hi},"verdict":"{}"}}"#,
                    look.alpha,
                    verdict.status(true)
                ));
            }
            if decisions.iter().all(Option::is_some) {
                break;
            }
        }
        let rows = decisions
            .into_iter()
            .flatten()
            .collect::<Vec<_>>()
            .join(",");
        Ok((
            stop,
            format!(
                r#""auto_stop":{{"rule":"lan_demets_obf","interval":"clopper_pearson","alpha":{},"min_yield":{},"n_max":{},"points":[{rows}]}}, "descriptive":{{"mean":"after_stopping","sigma":"after_stopping","cpk":"after_stopping"}},"#,
                self.alpha, self.target, self.max
            ),
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    // Independent Bernoulli recursion with absorbing boundaries. This checks
    // the whole sequential experiment, including the probability left over.
    fn operating_characteristic(rule: &Rule, rate: f64) -> (f64, f64, f64) {
        let mut mass = vec![1.];
        let (mut pass, mut fail, mut mean) = (0., 0., 0.);
        for look in rule.looks(1) {
            let n = look.n as usize;
            while mass.len() <= n {
                mass.push(0.);
                for i in (1..mass.len()).rev() {
                    mass[i] = (1. - rate) * mass[i] + rate * mass[i - 1]
                }
                mass[0] *= 1. - rate;
            }
            for (i, p) in mass.iter_mut().enumerate() {
                if (n - i) as u64 >= look.pass_count {
                    pass += *p
                } else if i as u64 >= look.fail_count {
                    fail += *p
                } else if look.n < rule.max {
                    continue;
                }
                mean += look.n as f64 * *p;
                *p = 0.;
            }
        }
        (pass, fail, mean)
    }

    #[test]
    fn exact_spending_and_operating_characteristics() {
        let rule = Rule {
            target: 0.99,
            max: 8192,
            alpha: 0.05,
        };
        let looks = rule.looks(1);
        assert!((looks[0].alpha / 6.059665101657736e-109 - 1.).abs() < 1e-11);
        assert_eq!(
            looks.iter().map(|l| l.fail_count).collect::<Vec<_>>(),
            [59, 45, 36, 32, 33, 41, 61, 102]
        );
        assert_eq!(
            looks.iter().map(|l| l.pass_count).collect::<Vec<_>>(),
            [65, 129, 257, 513, 1025, 2044, 4073, 8129]
        );
        for (rate, expected, yes, no) in [
            (0.001, 2165., 1., 0.),
            (0.005, 5050., 0.99950424, 0.),
            (0.01, 8177., 0.01813124, 0.01802993),
            (0.02, 3053., 0., 0.99999993),
            (0.2, 257., 0., 1.),
        ] {
            let (pass, fail, n) = operating_characteristic(&rule, rate);
            assert!(
                (pass - yes).abs() < 1e-7 && (fail - no).abs() < 1e-7 && (n - expected).abs() < 0.5
            );
            let coverage = Rule {
                max: 2048,
                target: 1. - rate,
                alpha: 0.05,
            };
            let (a, b, _) = operating_characteristic(&coverage, rate);
            assert!((0.018..0.047).contains(&(a + b)));
        }
        assert_eq!(interval(64, 0, 64, 0.05), [0., 1.]);
    }
}
