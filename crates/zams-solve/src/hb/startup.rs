//! Thermal startup on the tuned branch. Integrate in log current to keep
//! the many small-signal e-folds as well resolved as the saturation region.
use super::*;
use envelope::{charge_samples, ChargeHistory, Step};

pub(super) struct History {
    previous: Point,
    older: Point,
    charge: ChargeHistory,
    alpha: f64,
    beta: f64,
}

impl History {
    pub(super) fn solve(&self, net: &mut Network, x: Spectrum, a: f64) -> Result<Spectrum> {
        Step {
            driven: &net.driven,
            previous: &self.previous.x,
            older: &self.older.x,
            last_carrier: &self.previous.x[1],
            history: &self.charge,
            alpha: self.alpha,
            beta: self.beta,
        }
        .newton_into(x, a, &mut net.blocks, &mut net.scratch)
    }
}

// Eigenvalues of G^-1 C are -1/p for finite bias poles p. Ignore
// algebraic zeros and growing poles of the unstarted sustaining network.
fn bias_tau((g, c): &Jacobian, band: [f64; 2], k: usize) -> Result<f64> {
    let mut lu = crate::linear::SparseFactor::analyze(g)?;
    lu.factor(g)?;
    let n = g.dim();
    let mut work = vec![0.; n];
    let roots = crate::floquet::projected_values(n, n, 24, |v| {
        let mut q = c.product(v);
        lu.solve(&mut q, &mut work);
        Ok(q)
    })
    .map_err(|e| error(format!("resonator bias poles: {e}")))?;
    Ok(roots
        .into_iter()
        .filter(|z| z.re > 0.)
        .map(|z| {
            // In the frame of harmonic h, the pole is p - j h omega.
            // A weakly damped overtone far from every retained harmonic
            // follows the envelope on the beat time scale. Use the closest
            // approach between the starting and saturated frequencies.
            let pole = Z::new(1., 0.) / z;
            let freq = pole.im.abs();
            let detuning = (1..=k).fold(freq, |nearest, h| {
                let [a, b] = band.map(|w| w * h as f64);
                nearest.min((freq - freq.clamp(a.min(b), a.max(b))).abs())
            });
            pole.re.hypot(detuning).recip()
        })
        .fold(0., f64::max))
}

impl Network {
    pub(super) fn startup(
        &mut self,
        start: &Point,
        end: &Point,
        r0: f64,
    ) -> Result<(f64, f64, bool)> {
        let tau = 2. * self.arm.l / (-r0 - self.arm.r);
        let band = [start, end].map(|p| self.arm.ws * (1. + p.delta));
        let target = end.a;
        if bias_tau(&self.driven.jacobian, band, start.x.len() - 1)? > 0.05 * tau {
            let (a, b) = self.coupled(start, target, tau)?;
            return Ok((a, b, true));
        }
        let t10 = self.integrate(start, start.a, 0.1 * target)?;
        let t90 = t10 + self.integrate(start, 0.1 * target, 0.9 * target)?;
        Ok((t10, t90, false))
    }

    fn integrate(&mut self, start: &Point, lo: f64, hi: f64) -> Result<f64> {
        if hi <= start.a {
            return Ok(0.);
        }
        let lo = lo.max(start.a);
        let mut previous = f64::INFINITY;
        for n in [8, 16, 32, 64, 128, 256, 512] {
            let mut x = start.clone();
            let step = (hi / lo).ln() / n as f64;
            let mut sum = 0.;
            for i in 0..=n {
                x = self.tuned(&x, lo * (step * i as f64).exp(), None)?;
                let dt = self.inverse_growth(&x)?;
                sum += dt
                    * if i == 0 || i == n {
                        1.
                    } else if i % 2 == 0 {
                        2.
                    } else {
                        4.
                    };
            }
            let current = sum * step / 3.;
            if (current - previous).abs() <= 1e-4 * current {
                return Ok(current);
            }
            previous = current;
        }
        Err(error("resonator startup quadrature step cap"))
    }

    fn coupled(&mut self, start: &Point, target: f64, tau: f64) -> Result<(f64, f64)> {
        let system = &self.driven.system;
        let dt = tau / 48.;
        let mut history = History {
            charge: ChargeHistory::stationary(system, &start.x, system.n)?,
            previous: start.clone(),
            older: start.clone(),
            alpha: 1. / dt,
            beta: 0.,
        };
        let mut t10 = 0.;
        for index in 0..20000 {
            let old = history.previous.a;
            let slope = (old / history.older.a).ln();
            let mut change = if index == 0 { dt / tau } else { slope };
            let mut x = history.previous.clone();
            let mut converged = false;
            for _ in 0..16 {
                x = self.tuned(&x, old * change.exp(), Some(&history))?;
                // Step already differentiates the network charges. Only
                // the series arm's reactance derivative remains outside.
                let rate = -(x.z.re + self.arm.r) / self.arm.slope(x.delta);
                let next = (rate + history.beta * slope) / history.alpha;
                if (next - change).abs() < 1e-8 {
                    converged = true;
                    break;
                }
                change = next;
            }
            if !converged {
                return Err(error("resonator coupled BDF2 iteration cap"));
            }
            let time = |level: f64| dt * (index as f64 + (level / old).ln() / change);
            if old < 0.1 * target && x.a >= 0.1 * target {
                t10 = time(0.1 * target);
            }
            if old < 0.9 * target && x.a >= 0.9 * target {
                return Ok((t10, time(0.9 * target)));
            }
            history.alpha = 1.5 / dt;
            history.beta = 0.5 / dt;
            let system = &self.driven.system;
            history
                .charge
                .advance(charge_samples(system, &x.x, system.n)?);
            history.older = std::mem::replace(&mut history.previous, x);
        }
        Err(error("resonator coupled BDF2 step cap"))
    }
}
