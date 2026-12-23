use super::*;
use std::collections::VecDeque;
mod cma;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Method {
    Adjoint,
    FdSqp,
    Cma(u64),
}
#[derive(Debug)]
pub struct Outcome {
    pub passed: bool,
    pub fe: f64,
    pub status: String,
    pub deck: String,
    pub trace: Vec<String>,
    pub ledger: Ledger,
    pub bits: Vec<u64>,
    pub initial: f64,
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn axpy(x: &mut [f64], alpha: f64, y: &[f64]) {
    for (x, y) in x.iter_mut().zip(y) {
        *x += alpha * y
    }
}
fn delta(a: &[f64], b: &[f64]) -> VecF {
    a.iter().zip(b).map(|(x, y)| x - y).collect()
}

#[derive(Default)]
struct Memory(VecDeque<(VecF, VecF, f64)>);
impl Memory {
    fn update(&mut self, s: VecF, y: VecF) {
        let sy = dot(&s, &y);
        if sy > 1e-10 * (dot(&s, &s) * dot(&y, &y)).sqrt() {
            if self.0.len() == 8 {
                self.0.pop_front();
            }
            self.0.push_back((s, y, 1. / sy))
        }
    }
    fn direction(&self, mut q: VecF) -> VecF {
        let mut a = vec![];
        for (s, y, r) in self.0.iter().rev() {
            let alpha = r * dot(s, &q);
            axpy(&mut q, -alpha, y);
            a.push(alpha)
        }
        if let Some((_, y, r)) = self.0.back() {
            for v in &mut q {
                *v /= r * dot(y, y)
            }
        }
        for (s, y, r) in &self.0 {
            let beta = r * dot(y, &q);
            axpy(&mut q, a.pop().unwrap() - beta, s)
        }
        q.into_iter().map(|v| -v).collect()
    }
}
struct Al {
    lambda: VecF,
    rho: f64,
}
impl Al {
    fn weights(&self, g: &[f64]) -> VecF {
        g.iter()
            .zip(&self.lambda)
            .map(|(g, l)| (l + self.rho * g).max(0.))
            .collect()
    }
    fn merit(&self, g: &[f64]) -> f64 {
        let w = self.weights(g);
        dot(&w, &w) / (2. * self.rho)
    }
    fn gradient(&self, g: &[f64], jac: &[VecF]) -> VecF {
        let mut v = vec![0.; jac[0].len()];
        for (w, row) in self.weights(g).into_iter().zip(jac) {
            axpy(&mut v, w, row)
        }
        v
    }
}
// Dual coordinate ascent for the elastic linearized constraints with
// unit primal Hessian and box/trust projection. Re-linearize after each step.
fn sqp(p: &Point, jac: &[VecF], radius: f64) -> VecF {
    let n = jac[0].len();
    let mut dual = vec![0.; jac.len()];
    let mut raw = vec![0.; n];
    let mut d = raw.clone();
    for _ in 0..50 {
        for ((a, row), g) in dual.iter_mut().zip(jac).zip(&p.g) {
            let h = dot(row, row);
            if h == 0. {
                continue;
            }
            let new = (*a + (g + dot(row, &d) - *a * 1e-4) / (h + 1e-4)).max(0.);
            axpy(&mut raw, *a - new, row);
            *a = new;
            for i in 0..n {
                d[i] = raw[i].clamp((-p.x[i]).max(-radius), (1. - p.x[i]).min(radius))
            }
        }
    }
    d
}
fn project(x: &[f64], d: &mut [f64], radius: f64) {
    for (v, &t) in d.iter_mut().zip(x) {
        if (t == 0. && *v < 0.) || (t == 1. && *v > 0.) {
            *v = 0.
        }
    }
    let size = d.iter().map(|v| v.abs()).fold(0., f64::max);
    if size == 0. {
        return;
    }
    for (v, t) in d.iter_mut().zip(x) {
        *v = (*v * radius / size).clamp(-t, 1. - t)
    }
}
fn changed(a: &Point, b: &Point) -> bool {
    a.readings.iter().zip(&b.readings).any(|(a, b)| {
        a.cells.len() != b.cells.len()
            || a.cells
                .iter()
                .zip(&b.cells)
                .any(|(a, b)| a.model != b.model || a.bounds != b.bounds)
    })
}

impl Evaluation<'_> {
    fn jacobian(&mut self, p: &Point, fd: bool, phase: Phase) -> Option<Vec<VecF>> {
        let c = self.case;
        let mut jac = vec![vec![0.; c.n()]; p.g.len()];
        let stride = c.limits.len() * 2;
        for (k, active) in p.active(c).into_iter().enumerate() {
            if !active && phase != Phase::Edge {
                continue;
            }
            let rows = &mut jac[k * stride..(k + 1) * stride];
            if fd {
                for i in 0..c.n() {
                    let mut x = p.x.clone();
                    let h = if x[i] + 1e-5 <= 1. { 1e-5 } else { -1e-5 };
                    x[i] += h;
                    let mut q = self.one(k, &x, false, Phase::ForwardFd, None)?;
                    let mut span = h;
                    if q.cells
                        .iter()
                        .zip(&p.readings[k].cells)
                        .any(|(a, b)| a.model != b.model)
                    {
                        x[i] = p.x[i] - h;
                        if !(0. ..=1.).contains(&x[i]) {
                            return None;
                        }
                        q = self.one(k, &x, false, Phase::ForwardFd, None)?;
                        span = -h;
                    }
                    for (j, v) in residuals(c, &q).iter().enumerate() {
                        rows[j][i] = (v - p.g[k * stride + j]) / span
                    }
                }
            } else {
                let r = self.one(k, &p.x, true, phase, None)?;
                for (i, col) in r.columns.iter().enumerate() {
                    for (j, v) in col.iter().enumerate() {
                        let [a, b] = scales(c.limits[j]);
                        rows[2 * j][i] = -v * c.vars[i].span() / a;
                        rows[2 * j + 1][i] = v * c.vars[i].span() / b;
                    }
                }
            }
        }
        Some(jac)
    }

    // The preregistered cells are the output MOS, controlled by wo/lo.
    // Infer the lookup-width scale from the selected cell (including fixed nf).
    fn clip(&self, p: &Point, x: &[f64]) -> Option<VecF> {
        let c = self.case;
        let mut alpha = 1.;
        for r in &p.readings {
            for cell in &r.cells {
                for (key, t, offset) in [("wo", cell.width, 2), ("lo", cell.length, 0)] {
                    let Some(i) = c.position(key) else { continue };
                    let v = &c.vars[i];
                    let dt = t * (v.value(x[i]) / v.value(p.x[i]) - 1.);
                    if dt == 0. {
                        continue;
                    }
                    let edge = cell.bounds[offset + usize::from(dt > 0.)];
                    let fraction = (edge - t) / dt;
                    if fraction >= 0. && fraction < alpha {
                        alpha = fraction
                    }
                }
            }
        }
        if alpha >= 1. {
            return None;
        }
        // Stay inside the selected side of the router's roundoff band.
        let u = (alpha - 1e-12).max(0.);
        Some(p.x.iter().zip(x).map(|(t, v)| t + u * (v - t)).collect())
    }

    fn local(&mut self, mut p: Point, method: Method, polish: bool) -> Point {
        let fd = method == Method::FdSqp;
        let mut al = Al {
            lambda: vec![0.; p.g.len()],
            rho: 10.,
        };
        let mut mem = Memory::default();
        let mut radius = if polish { 0.12 } else { 0.25 };
        let mut previous: Option<(VecF, VecF)> = None;
        let mut fresh = None;
        let mut accepted = 0;
        let mut attempts = 0;
        let mut force_fd = false;
        let phase = if polish { Phase::Polish } else { Phase::Trial };
        while !p.closed() && self.budget() && attempts < if polish { 5 } else { 64 } {
            let gphase = if polish {
                Phase::Polish
            } else {
                Phase::Gradient
            };
            let Some(jac) = fresh
                .take()
                .or_else(|| self.jacobian(&p, fd || force_fd, gphase))
            else {
                break;
            };
            let gradient = al.gradient(&p.g, &jac);
            if let Some((x, g)) = previous.take() {
                mem.update(delta(&p.x, &x), delta(&gradient, &g));
            }
            self.trace.push(format!(
                "{:?} {:?} {:?} {} {}",
                p.x,
                al.lambda,
                p.active(self.case),
                accepted,
                self.fe()
            ));
            if !self.budget() {
                break;
            }
            let mut d = if fd {
                sqp(&p, &jac, radius)
            } else {
                mem.direction(gradient.clone())
            };
            if !fd {
                project(&p.x, &mut d, radius);
                if dot(&gradient, &d) >= 0. {
                    d = gradient.iter().map(|g| -g).collect();
                    project(&p.x, &mut d, radius);
                }
            }
            // If a frozen adaptive mesh gives a vanishing or persistently
            // rejected direction, remeasure the slopes on perturbed meshes.
            if dot(&d, &d) < 1e-24 || radius < 1e-6 {
                if !fd && !force_fd {
                    force_fd = true;
                    radius = 0.025;
                    mem = Memory::default();
                    continue;
                }
                break;
            }
            let mut x = p.x.clone();
            axpy(&mut x, 1., &d);
            let clipped = self.clip(&p, &x);
            let mut take = None;
            for target in clipped.iter().chain(std::iter::once(&x)) {
                if target == &p.x {
                    continue;
                }
                if !self.budget() || (polish && attempts >= 5) {
                    break;
                }
                attempts += 1;
                let crossing = clipped.is_some() && target == &x;
                let Some(q) = self.forward(target, if crossing { Phase::Edge } else { phase })
                else {
                    self.ledger.rejected += 1;
                    continue;
                };
                let edge = changed(&p, &q);
                let mut next = None;
                if edge {
                    mem = Memory::default();
                    next = self.jacobian(&q, fd, Phase::Edge);
                    if next.is_none() {
                        self.ledger.rejected += 1;
                        continue;
                    }
                }
                let actual = al.merit(&p.g) - al.merit(&q.g);
                let step = delta(target, &p.x);
                let linear: Vec<_> =
                    p.g.iter()
                        .zip(&jac)
                        .map(|(g, j)| g + dot(j, &step))
                        .collect();
                let predicted = al.merit(&p.g) - al.merit(&linear);
                let ratio = if predicted > 0. {
                    actual / predicted
                } else {
                    0.
                };
                if q.closed() || (actual > 0. && (edge || ratio >= 0.1)) {
                    if ratio >= 0.75 {
                        radius = (2. * radius).min(1.);
                    }
                    take = Some((q, next));
                    break;
                }
                self.ledger.rejected += 1;
            }
            if let Some((q, next)) = take {
                accepted += 1;
                force_fd = false;
                if accepted % 3 == 0 {
                    al.lambda = al.weights(&q.g);
                    al.rho = (al.rho * 2.).min(1e6);
                    self.trace
                        .push(format!("multipliers {:?} {}", al.lambda, al.rho));
                    mem = Memory::default();
                } else if next.is_none() {
                    previous = Some((p.x.clone(), gradient));
                }
                p = q;
                fresh = next;
            } else {
                // A rejected trial changes only the trust box. Keep the
                // Jacobian at the unchanged point, including for FD-SQP.
                fresh = Some(jac);
                radius *= 0.5;
            }
        }
        p
    }

    pub fn snaps(&self, p: &Point) -> Vec<VecF> {
        let c = self.case;
        let mut points = vec![p.x.clone()];
        for (i, v) in c.vars.iter().enumerate().skip(c.n()) {
            let width = c.position("wo").or_else(|| c.position("wi"));
            let ratio = width.map_or(1., |j| c.vars[j].value(p.x[j]) / c.vars[j].start);
            let ideal = (v.start * ratio).clamp(v.lo, v.hi);
            let mut choices = vec![ideal.floor()];
            if ideal.ceil() != ideal.floor() {
                choices.push(ideal.ceil())
            }
            points = points
                .iter()
                .flat_map(|x| {
                    choices.iter().map(move |&choice| {
                        let mut x = x.clone();
                        x[i] = v.unit(choice);
                        x
                    })
                })
                .collect();
        }
        points
    }

    fn finish(&mut self, p: Point, method: Method) -> Option<Point> {
        if !self.budget() && !p.closed() {
            return None;
        }
        let mut finalists = Vec::new();
        if self.case.n() == self.case.vars.len() {
            finalists.push(p)
        } else {
            // The input point already contains a complete forward sweep.
            for x in self.snaps(&p) {
                if let Some(q) = self.forward(&x, Phase::Snap) {
                    self.trace
                        .push(format!("snap {:?} {:?}", q.x, q.active(self.case)));
                    if changed(&p, &q)
                        && self
                            .jacobian(&q, method == Method::FdSqp, Phase::Edge)
                            .is_none()
                    {
                        continue;
                    }
                    finalists.push(q);
                }
            }
        }
        finalists.sort_by(|a, b| a.loss().total_cmp(&b.loss()));
        // Polish the best snapped assignment only, never more than five
        // fixed-integer trials across the entire search.
        for (index, mut q) in finalists.into_iter().enumerate() {
            if index == 0 && !q.closed() && self.case.n() < self.case.vars.len() && self.budget() {
                q = self.local(q, method, true);
            }
            if q.closed() {
                if let Some(cold) = self.cold(&q.x, StartMode::Cold).filter(Point::closed) {
                    return Some(cold);
                }
            }
        }
        None
    }
}
pub fn optimize(case: &Case, method: Method) -> Outcome {
    let mut eval = Evaluation::new(case);
    let first = eval.forward(&case.start(), Phase::Initial);
    let initial = first.as_ref().map_or(f64::INFINITY, |p| p.worst().1);
    let signed = first.and_then(|p| {
        let p = match method {
            Method::Cma(seed) => eval.cma(p, seed),
            _ => eval.local(p, method, false),
        };
        eval.finish(p, method)
    });
    let passed = signed.is_some();
    let bits = signed
        .iter()
        .flat_map(|p| &p.readings)
        .flat_map(|r| &r.y)
        .map(|v| v.to_bits())
        .collect();
    let best = signed.or_else(|| eval.best.clone());
    let x = best.as_ref().map_or_else(|| case.start(), |b| b.x.clone());
    let fe = eval.fe();
    let mut status = if passed {
        "PASS".to_owned()
    } else {
        let worst = best.as_ref().map_or("unresolved".into(), |b| {
            let (i, value) = b.worst();
            let n = case.limits.len();
            format!(
                "corner={} spec={} normalized={value}",
                1 + i / (2 * n),
                case.probes.split(';').nth(i / 2 % n).unwrap()
            )
        });
        let stop = if !eval.budget() {
            "budget"
        } else if eval.best.is_none() {
            "initial solve"
        } else {
            "search stopped"
        };
        format!(
            "NO_FEASIBLE_POINT_FOUND best={:?} worst={worst} FE={fe} stop={stop}",
            case.physical(&x)
        )
    };
    status.push_str(&format!(" solver_failures={}", eval.ledger.failures.len()));
    if case.parasitics.is_some() && case.start() != x {
        status.push_str(" pre-layout, parasitics extracted from old geometry")
    }
    Outcome {
        passed,
        fe,
        status,
        deck: case.render(&x),
        trace: eval.trace,
        ledger: eval.ledger,
        bits,
        initial,
    }
}
