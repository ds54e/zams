use super::Expr;

pub(crate) fn difference(a: Expr, b: Expr) -> Expr {
    Expr::Op("-".into(), Box::new(a), Box::new(b))
}

// Compare the winning operands of each half, avoiding a quadratic list of pairs.
fn extrema(name: &str, args: &[Expr], out: &mut Vec<Expr>) -> Expr {
    if let [arg] = args {
        return arg.clone();
    }
    let (a, b) = args.split_at(args.len() / 2);
    let left = extrema(name, a, out);
    let right = extrema(name, b, out);
    out.push(difference(left.clone(), right.clone()));
    Expr::Call(name.into(), vec![left, right])
}

type Curve = (std::sync::Arc<[f64]>, Expr);

pub(crate) fn thresholds(expr: &Expr, out: &mut Vec<Expr>, rounding: &mut Vec<Expr>) {
    let mut curves = Vec::new();
    collect(expr, out, rounding, &mut curves);
    for (points, input) in curves {
        out.extend(
            points
                .iter()
                .map(|&x| difference(input.clone(), Expr::Number(x))),
        );
    }
}

#[derive(Default)]
pub(crate) struct SlopeGuards {
    tests: Vec<Expr>,
    curves: Vec<Curve>,
}

impl SlopeGuards {
    pub fn new(expr: &Expr) -> Self {
        let mut guards = Self::default();
        collect(expr, &mut guards.tests, &mut Vec::new(), &mut guards.curves);
        guards
    }

    pub fn inputs(&mut self) -> impl Iterator<Item = &mut Expr> {
        self.tests
            .iter_mut()
            .chain(self.curves.iter_mut().map(|(_, input)| input))
    }

    pub fn predicates(self) -> impl Iterator<Item = impl Fn(f64, &[f64], &[f64]) -> bool> {
        let tests = self.tests.into_iter().map(|e| (e, None));
        // The solver bisects Boolean guards in order, shortening the step
        // after each change. In reflected Gray code, bit b flips only at
        // odd multiples of 2^b. After testing higher bits, a monotone step
        // can cross at most one such boundary, even on a descending ramp.
        let bits = self.curves.into_iter().flat_map(|(points, input)| {
            (0..=points.len().ilog2())
                .rev()
                .map(move |bit| (input.clone(), Some((points.clone(), bit))))
        });
        tests.chain(bits).map(|(guard, bit)| {
            move |t, values: &[f64], rates: &[f64]| {
                let (value, rate) = guard.time_path(values, t, rates);
                let above = |k| value > k || (value == k && rate >= 0.);
                match &bit {
                    None => above(0.),
                    Some((points, bit)) => {
                        let interval = points.partition_point(|&x| above(x));
                        let gray = interval ^ (interval >> 1);
                        gray & (1 << bit) != 0
                    }
                }
            }
        })
    }
}

fn collect(expr: &Expr, out: &mut Vec<Expr>, rounding: &mut Vec<Expr>, curves: &mut Vec<Curve>) {
    match expr {
        Expr::Neg(a) => collect(a, out, rounding, curves),
        Expr::Pwl(points, input) => {
            curves.push((points.iter().map(|p| p.0).collect(), *input.clone()));
            collect(input, out, rounding, curves);
        }
        Expr::Table(table, input) => {
            // TABLE emits each center before its smoothing edges. Keep all
            // three, in crossing order, with one transition per abscissa.
            let mut knots: Vec<_> = table.knots().collect();
            sort_unique(&mut knots);
            curves.push((knots.into(), *input.clone()));
            collect(input, out, rounding, curves);
        }
        Expr::Op(op, a, b) => {
            if super::is_comparison(op) {
                out.push(difference(*a.clone(), *b.clone()));
            } else if op == "%" {
                let quotient = Expr::Op("/".into(), a.clone(), b.clone());
                rounding.push(Expr::Call("int".into(), vec![quotient]));
            }
            collect(a, out, rounding, curves);
            collect(b, out, rounding, curves);
        }
        Expr::Call(name, args) => {
            if matches!(name.as_str(), "min" | "max") {
                extrema(name, args, out);
            } else if name == "pwl" {
                for knot in args[1..].as_chunks::<2>().0 {
                    out.push(difference(args[0].clone(), knot[0].clone()));
                }
            } else if name == "limit" {
                for bound in &args[1..] {
                    out.push(difference(args[0].clone(), bound.clone()));
                }
            } else if super::core::is_rounding(name) {
                rounding.push(expr.clone());
            } else if matches!(
                name.as_str(),
                "abs" | "if" | "not" | "!" | "sgn" | "sign" | "u" | "uramp" | "atan2" | "pwrs"
            ) {
                out.push(args[0].clone());
            }
            for arg in args {
                collect(arg, out, rounding, curves);
            }
        }
        _ => (),
    }
}

// Only a change of discrete level can impose an impulse on the load.
// Leave continuous branches, including steep ramps, under ordinary LTE.
pub(crate) fn discrete_levels(expr: &Expr) -> bool {
    match expr {
        Expr::Number(_) => true,
        Expr::Neg(x) | Expr::Table(_, x) => discrete_levels(x),
        Expr::Op(op, a, b) => {
            super::is_comparison(op)
                || matches!(op.as_str(), "&&" | "||")
                || (discrete_levels(a) && discrete_levels(b))
        }
        Expr::Call(name, args) if name == "if" => args[1..].iter().all(discrete_levels),
        Expr::Call(name, _) => matches!(name.as_str(), "u" | "sign" | "sgn" | "not" | "!"),
        _ => false,
    }
}

// First representable time on the new side of a fixed comparison.
// Keep strict comparisons and either operand order consistent with PWL.
pub(crate) fn time_step(expr: &Expr) -> Option<f64> {
    let Expr::Op(op, a, b) = expr else {
        return None;
    };
    if !matches!(op.as_str(), "<" | "<=" | ">" | ">=") {
        return None;
    }
    let bound = match (&**a, &**b) {
        (Expr::Time, bound) | (bound, Expr::Time) => bound,
        _ => return None,
    };
    let t = bound.constant_value().ok()?;
    if t <= 0. {
        return None;
    }
    Some(if expr.value(&[], t) == expr.value(&[], t.next_down()) {
        t.next_up()
    } else {
        t
    })
}

// A law whose only use of time is a set of threshold tests is exactly
// piecewise constant. Repeated PWL knots carry its two limits through the
// ordinary source jump machinery, even for pulses narrower than a step.
pub(crate) fn stepped_current(expr: &Expr) -> Option<Vec<(f64, f64)>> {
    fn collect(e: &Expr, times: &mut Vec<f64>) -> Option<()> {
        match e {
            Expr::Number(_) => (),
            Expr::Neg(x) | Expr::Table(_, x) | Expr::Pwl(_, x) => collect(x, times)?,
            Expr::Op(_, a, b) => {
                if let Some(t) = time_step(e) {
                    times.push(t);
                } else {
                    collect(a, times)?;
                    collect(b, times)?;
                }
            }
            Expr::Call(name, args) if name != "ddt" => {
                for arg in args {
                    collect(arg, times)?;
                }
            }
            _ => return None,
        }
        Some(())
    }
    let mut times = Vec::new();
    collect(expr, &mut times)?;
    sort_unique(&mut times);
    let mut level = expr.value(&[], 0.);
    let mut points = vec![(0., level)];
    for t in times {
        let next = expr.value(&[], t);
        if !t.is_finite() || !next.is_finite() || !level.is_finite() {
            return None;
        }
        if next != level {
            points.extend([(t, level), (t, next)]);
            level = next;
        }
    }
    (points.len() > 1).then_some(points)
}

pub(crate) fn sort_unique(phases: &mut Vec<f64>) {
    phases.sort_by(f64::total_cmp);
    phases.dedup();
}

pub(crate) fn crossings(grid: &[f64], mut value: impl FnMut(f64) -> f64, phases: &mut Vec<f64>) {
    let mut left = value(grid[0]);
    for pair in grid.windows(2) {
        let (mut a, mut b) = (pair[0], pair[1]);
        let right = value(b);
        if left != 0. && right != 0. && left.is_sign_negative() != right.is_sign_negative() {
            for _ in 0..64 {
                let mid = 0.5 * (a + b);
                if mid == a || mid == b {
                    break;
                }
                let v = value(mid);
                if v == 0. {
                    a = mid;
                    b = mid;
                    break;
                }
                if v.is_sign_negative() == left.is_sign_negative() {
                    a = mid;
                } else {
                    b = mid;
                }
            }
            phases.extend([a, 0.5 * (a + b), b]);
        }
        left = right;
    }
}

#[test]
fn pwl_guards_find_the_first_knot_in_either_direction() -> crate::Result<()> {
    use std::fmt::Write;
    let mut law = "pwl(v(a)".to_owned();
    for i in 0..4000 {
        write!(law, ",{i},{}", i % 2).unwrap();
    }
    let mut expr = Expr::parse(&(law + ")"))?;
    expr.bind(&mut |_| Ok(Expr::Input(0)))?;
    expr.compile_pwl();
    let mut guards = SlopeGuards::new(&expr);
    assert_eq!(guards.inputs().count(), 1);
    let bits = guards.predicates().collect::<Vec<_>>();
    assert_eq!(bits.len(), 12);
    let code = |x, rate| {
        bits.iter()
            .fold(0, |n, test| 2 * n + usize::from(test(0., &[x], &[rate])))
    };
    for i in 0..4000 {
        let before = code(i as f64 - 0.5, 1.);
        let after = code(i as f64 + 0.5, -1.);
        assert_eq!(code(i as f64, -1.), before);
        assert_eq!(code(i as f64, 1.), after);
        assert_ne!(before, after);
    }
    // Model the solver's successive step truncations on a linear ramp.
    for (start, mut end) in [
        (-0.5_f64, 3999.5_f64),
        (3999.5, -0.5),
        (24.5, 200.),
        (33.5, 5.),
    ] {
        let rate = (end - start).signum();
        for test in &bits {
            let side = |x| test(0., &[x], &[rate]);
            if side(start) != side(end) {
                let mut left = start;
                while left.midpoint(end) != left && left.midpoint(end) != end {
                    let mid = left.midpoint(end);
                    if side(mid) == side(start) {
                        left = mid;
                    } else {
                        end = mid;
                    }
                }
            }
        }
        assert_eq!(end, start + rate * 0.5);
    }
    Ok(())
}

#[test]
fn table_retests_shortened_steps_across_three_knots() -> crate::Result<()> {
    use zams_solve::{Config, Simulator};

    let dir = crate::Scratch::new()?;
    let path = dir.0.join("ramp.sp");
    std::fs::write(
        &path,
        "TABLE ramp
V1 a 0 PWL(0 0 4 4)
E1 b 0 TABLE {v(a)} = (1.5,0) (6.5,1)
R1 b 0 1k
.tran 3 3
.end
",
    )?;
    let deck = crate::deck::load_transient_deck(&path, &Default::default())?;
    let config = Config {
        initial_step: 3.,
        max_step: 3.,
        adaptive: false,
        ..Default::default()
    };
    let mut sim = Simulator::new(deck.circuit()?, config, vec![], true)?;
    // The low Gray bit agrees at 0 and 3. Only re-testing it after the
    // high bit cuts the trial to 1.5 finds the first smoothing edge at 1.
    for expected in [1., 1.5, 2., 3.] {
        assert_eq!(sim.step(3.)?.0.end, expected);
    }
    Ok(())
}

#[test]
fn piecewise_thresholds() -> crate::Result<()> {
    let expr = Expr::parse("limit(time,1,2)+min(3,8,time)+max(0,4,time)+time%5")?;
    let (mut guards, mut rounding) = (vec![], vec![]);
    thresholds(&expr, &mut guards, &mut rounding);
    for t in [1., 2., 3., 4.] {
        assert!(guards.iter().any(|g| g.value(&[], t) == 0.), "{t}");
    }
    assert_eq!(rounding[0].value(&[], 5.), 1.);
    Ok(())
}
