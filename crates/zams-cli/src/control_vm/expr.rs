//! Element-wise control expressions. Scalars broadcast, unrelated grids do not.
use super::{Rc, Result, Scale, State, Units};
use std::io::Write as _;
use zams_solve::{expr as core, Complex64 as Z};

#[derive(Clone, PartialEq)]
pub(super) struct Vector {
    pub data: Vec<Z>,
    pub complex: bool,
    pub scale: Option<Rc<Scale>>,
    // Copies of open TF ports retain their infinity. Arithmetic creates
    // a new result, which must pass the usual finiteness check.
    pub open_resistance: bool,
}

fn real(x: f64) -> Z {
    Z::new(x, 0.)
}

fn differentiate_curve(x: &[f64], data: &[Z], slope: &mut Vec<Z>) -> Result<()> {
    if x.len() < 2 {
        return Err("deriv requires at least two samples per curve".into());
    }
    // Differentiate the local quadratic on nonuniform grids.
    // Two samples determine only a secant.
    for i in 0..x.len() {
        let a = i.saturating_sub(1).min(x.len().saturating_sub(3));
        let secant = |j: usize| -> Result<Z> {
            let dx = x[j + 1] - x[j];
            if dx == 0. {
                return Err("duplicate deriv scale value".into());
            }
            Ok((data[j + 1] - data[j]) * dx.recip())
        };
        let mut d = secant(a)?;
        if x.len() > 2 {
            let span = x[a + 2] - x[a];
            if span == 0. {
                return Err("duplicate deriv scale value".into());
            }
            d += (secant(a + 1)? - d) * (((x[i] - x[a]) + (x[i] - x[a + 1])) / span);
        }
        slope.push(d);
    }
    Ok(())
}

impl Vector {
    pub fn scalar(x: f64) -> Self {
        Self::real(vec![x])
    }
    pub fn real(values: Vec<f64>) -> Self {
        Self {
            data: values.into_iter().map(real).collect(),
            complex: false,
            scale: None,
            open_resistance: false,
        }
    }
    pub fn number(&self) -> Result<f64> {
        match self.data.as_slice() {
            [z] if z.im == 0. && z.re.is_finite() => Ok(z.re),
            _ => Err("expected a finite real scalar".into()),
        }
    }
    pub fn at(&self, i: usize) -> Z {
        self.data[if self.data.len() == 1 { 0 } else { i }]
    }
    pub fn check_scale(&self, scale: &Rc<Scale>) -> Result<()> {
        if self
            .scale
            .as_ref()
            .is_some_and(|own| !Rc::ptr_eq(own, scale) && own != scale)
        {
            return Err("incompatible vector scales".into());
        }
        Ok(())
    }
    fn binary(self, op: &str, rhs: Self, units: Units) -> Result<Self> {
        // Single operating points carry their own export scale, but act
        // as scalars in arithmetic (e.g. op2.i(v1) / op1.i(v1)).
        let scale = match (&self.scale, &rhs.scale) {
            (Some(a), Some(b)) if a.bias && b.bias && a != b => None,
            (Some(a), Some(b)) if a.bias => Some(b.clone()),
            (Some(a), Some(b)) if b.bias => Some(a.clone()),
            (Some(a), _) => {
                rhs.check_scale(a)?;
                Some(a.clone())
            }
            (None, b) => b.clone(),
        };
        let len = self.data.len().max(rhs.data.len());
        if [&self, &rhs]
            .iter()
            .any(|v| v.data.len() != len && v.data.len() != 1)
        {
            return Err("incompatible vector lengths".into());
        }
        let scalar = core::binary(op).ok_or_else(|| format!("unknown operator {op}"))?;
        let complex = (self.complex || rhs.complex)
            && matches!(op, "+" | "-" | "*" | "/" | "^" | "**" | "pow");
        let mut data = Vec::with_capacity(len);
        for i in 0..len {
            let (a, b) = (self.at(i), rhs.at(i));
            data.push(match op {
                "==" if self.complex || rhs.complex => real(f64::from(a == b)),
                "!=" if self.complex || rhs.complex => real(f64::from(a != b)),
                "atan2" if units == Units::Degrees => real(scalar(a.re, b.re).to_degrees()),
                _ if !complex => real(scalar(a.re, b.re)),
                "+" => a + b,
                "-" => a - b,
                "*" => a * b,
                "/" => a / b,
                // log(0) would put an infinity into the complex product.
                _ if a == Z::default() && b.im == 0. && b.re > 0. && b.re.is_finite() => {
                    Z::default()
                }
                _ => exp(log(a) * b),
            });
        }
        Ok(Self {
            data,
            complex,
            scale,
            open_resistance: false,
        })
    }
    fn unary(mut self, name: &str, units: Units) -> Result<Self> {
        self.open_resistance = false;
        let name = if name == "log" { "ln" } else { name };
        let phase = |x: f64| {
            if units == Units::Radians {
                x
            } else {
                x.to_degrees()
            }
        };
        let from_angle = |x: f64| {
            if units == Units::Degrees {
                x.to_radians()
            } else {
                x
            }
        };
        // Keep vector functions here and below in sync with check_call for compat.
        match name {
            "+" => return Ok(self),
            "length" => return Ok(Self::scalar(self.data.len() as f64)),
            "deriv" => {
                let scale = self.scale.as_ref().ok_or("deriv requires a scale")?;
                let x = &scale.axis;
                if x.len() != self.data.len() {
                    return Err("deriv scale length differs from vector".into());
                }
                let mut slope = Vec::with_capacity(x.len());
                if scale.outer.is_empty() {
                    differentiate_curve(x, &self.data, &mut slope)?;
                } else {
                    if scale.outer.len() != x.len() {
                        return Err("outer sweep length differs from scale".into());
                    }
                    // Match meas dc's contiguous runs of equal outer bias.
                    for curve in scale.outer.chunk_by(|a, b| a == b) {
                        let start = slope.len();
                        let end = start + curve.len();
                        differentiate_curve(&x[start..end], &self.data[start..end], &mut slope)?;
                    }
                }
                self.data = slope;
                return Ok(self);
            }
            "unitvec" | "vector" => {
                let n = self.number()?;
                if n < 1. || n.fract() != 0. {
                    return Err(format!("{name} requires a positive integer").into());
                }
                let n = n as usize;
                crate::limits::points(name, n)?;
                let mut v = Self::real(if name == "vector" {
                    (0..n).map(|i| i as f64).collect()
                } else {
                    vec![1.; n]
                });
                v.scale = Some(Rc::new(Scale {
                    name: "index".into(),
                    axis: (0..n).map(|i| i as f64).collect(),
                    ..Default::default()
                }));
                return Ok(v);
            }
            "avg" => {
                let mut sum = Z::default();
                for (i, z) in self.data.iter_mut().enumerate() {
                    sum += *z;
                    *z = sum * (1. / (i + 1) as f64);
                }
                return Ok(self);
            }
            "mean" | "sum" => {
                let mut z = self.data.iter().copied().fold(Z::default(), |a, b| a + b);
                if name != "sum" {
                    z = z * (1. / self.data.len() as f64);
                }
                self.data = vec![z];
                self.scale = None;
                return Ok(self);
            }
            "minimum" | "maximum" | "min" | "max" => {
                let it = self.data.iter().map(|z| z.re);
                return Ok(Self::scalar(match name {
                    "minimum" | "min" => crate::probe_core::minimum(it),
                    _ => crate::probe_core::maximum(it),
                }));
            }
            _ => {}
        }
        if name == "sqrt" && self.data.iter().any(|z| z.re < 0.) {
            self.complex = true;
        }
        let scalar = core::unary(name);
        let mut previous = None::<f64>;
        let mut offset = 0.;
        for z in &mut self.data {
            let x = z.re;
            *z = match name {
                "-" if self.complex => *z * -1.,
                "conj" => z.conj(),
                "exp" if self.complex => exp(*z),
                "ln" if self.complex => log(*z),
                "log10" if self.complex => log(*z) * std::f64::consts::LOG10_E,
                "sin" | "cos" | "tan" if self.complex => {
                    let (x, y) = (from_angle(x), from_angle(z.im));
                    let sin = Z::new(x.sin() * y.cosh(), x.cos() * y.sinh());
                    let cos = Z::new(x.cos() * y.cosh(), -x.sin() * y.sinh());
                    match name {
                        "sin" => sin,
                        "cos" => cos,
                        _ => sin / cos,
                    }
                }
                "sinh" | "cosh" | "tanh" if self.complex => {
                    let (sin, cos) = z.im.sin_cos();
                    match name {
                        "sinh" => Z::new(x.sinh() * cos, x.cosh() * sin),
                        "cosh" => Z::new(x.cosh() * cos, x.sinh() * sin),
                        _ => {
                            // Divide both parts by cosh(x) before taking the
                            // quotient so tanh stays finite for large |x|.
                            let t = x.tanh();
                            Z::new(t * cos, sin) / Z::new(cos, t * sin)
                        }
                    }
                }
                "sqrt" if self.complex => Z::new(
                    ((z.abs() + x) * 0.5).sqrt(),
                    ((z.abs() - x) * 0.5).sqrt().copysign(z.im),
                ),
                _ => real(match name {
                    "real" | "re" => x,
                    "imag" | "im" => z.im,
                    "mag" | "magnitude" => z.abs(),
                    "abs" if self.complex => z.abs(),
                    "db" | "db20" => 20. * z.abs().log10(),
                    "cph" => {
                        let angle = z.im.atan2(x);
                        if let Some(last) = previous {
                            if angle - last > std::f64::consts::PI {
                                offset -= std::f64::consts::TAU;
                            }
                            if last - angle > std::f64::consts::PI {
                                offset += std::f64::consts::TAU;
                            }
                        }
                        previous = Some(angle);
                        phase(angle + offset)
                    }
                    "ph" | "phase" | "arg" => phase(z.im.atan2(x)),
                    _ => {
                        let f = scalar.ok_or_else(|| format!("unknown function {name}"))?;
                        match name {
                            "sin" | "cos" | "tan" => f(from_angle(x)),
                            "asin" | "acos" | "atan" if units == Units::Degrees => {
                                f(x).to_degrees()
                            }
                            _ => f(x),
                        }
                    }
                }),
            }
        }
        self.complex &= matches!(
            name,
            "-" | "conj"
                | "exp"
                | "ln"
                | "sqrt"
                | "log10"
                | "sin"
                | "cos"
                | "tan"
                | "sinh"
                | "cosh"
                | "tanh"
        );
        Ok(self)
    }
}

fn exp(z: Z) -> Z {
    Z::new(z.im.cos(), z.im.sin()) * z.re.exp()
}
fn log(z: Z) -> Z {
    Z::new(z.abs().ln(), z.im.atan2(z.re))
}

#[derive(Debug)]
pub(super) struct UnknownVector(String);
impl std::fmt::Display for UnknownVector {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for UnknownVector {}

// The VM and compat must resolve aliases against the same saved names.
// Prefer literal matches, including names with a device-type prefix.
pub(crate) fn saved_vector<T>(key: &str, get: impl Fn(&str) -> Option<T>) -> Option<T> {
    saved_vector_or_variable(key, get, None)
}

pub(super) fn direct_vector<T>(key: &str, get: impl Fn(&str) -> Option<T>) -> Option<T> {
    get(key).or_else(|| get(&format!("v({key})")))
}

fn saved_vector_or_variable<T>(
    key: &str,
    get: impl Fn(&str) -> Option<T>,
    variable: Option<T>,
) -> Option<T> {
    direct_vector(key, &get)
        .or(variable)
        .or_else(|| {
            get(&format!(
                "i({})",
                key.strip_suffix("#branch").unwrap_or(key)
            ))
        })
        .or_else(|| {
            let source = key
                .strip_prefix("i(")
                .and_then(|s| s.strip_suffix(')'))
                .or_else(|| key.strip_suffix("#branch"))?;
            let path = super::alter_path(source);
            if path == source {
                return None;
            }
            get(&format!("i({path})"))
        })
}

fn probe_argument(arg: &str) -> &str {
    let arg = arg.trim();
    arg.strip_prefix('"')
        .and_then(|s| s.strip_suffix('"'))
        .unwrap_or(arg)
}

impl State {
    // A minus sign belongs to a name only for a known literal result.
    // Ordinary a-b, and explicitly spaced a - b, remain arithmetic.
    pub(super) fn measurement_end(&self, text: &str, end: usize) -> usize {
        if !text[end..].starts_with('-') {
            return end;
        }
        let length = end
            + text[end..]
                .bytes()
                .take_while(|c| c.is_ascii_alphanumeric() || b"_.-".contains(c))
                .count();
        let name = text[..length].to_ascii_lowercase();
        if self.plots[&self.current].measurements.contains_key(&name)
            || name.split_once('.').is_some_and(|(plot, key)| {
                self.plots
                    .get(plot)
                    .is_some_and(|p| p.measurements.contains_key(key))
            })
        {
            length
        } else {
            end
        }
    }

    pub(super) fn lookup(&self, name: &str) -> Result<Vector> {
        let (plot, key) = name
            .split_once('.')
            .filter(|(p, _)| self.plots.contains_key(*p))
            .unwrap_or((&self.current, name));
        let p = &self.plots[plot];
        // A node keeps its bare spelling, but an implicit branch alias
        // must not hide a supply variable. op1.vin still selects the plot.
        let constant = self.plots["const"].vars.get(key);
        let variable = constant.filter(|_| name == key);
        if let Some(v) = saved_vector_or_variable(key, |name| p.vector(name), variable)
            .or_else(|| self.plots[&self.current].measurements.get(name))
            .or(constant)
        {
            return Ok(v.clone());
        }
        match key {
            "pi" => Ok(Vector::scalar(std::f64::consts::PI)),
            "j" => Ok(Vector {
                data: vec![Z::new(0., 1.)],
                complex: true,
                scale: None,
                open_resistance: false,
            }),
            "v(0)" | "v(gnd)" => Ok(Vector::scalar(0.)),
            _ if p.params.contains_key(key) => Ok(Vector::scalar(p.params[key])),
            // An explicit save list is a binding restriction, including
            // for console print. Only unrestricted plots allow missing probes.
            _ if p.restricted_saves => {
                Err(format!("unknown vector {name} in {plot} (restricted save list)").into())
            }
            _ => Err(UnknownVector(format!("unknown vector {name} in {plot}")).into()),
        }
    }
    pub(super) fn eval_accepted(&self, s: &str) -> Result<Vector> {
        Context::Accepted(self).eval(s)
    }

    fn accepted_vector(&self, name: &str) -> Result<Vector> {
        let (plot, key) = name
            .split_once('.')
            .filter(|(p, _)| self.plots.contains_key(*p))
            .unwrap_or((&self.current, name));
        let p = &self.plots[plot];
        if p.let_names.contains(key) || self.plots["const"].vars.contains_key(key) {
            // A one-element variable broadcasts like a literal, even if it
            // was constructed with an index scale (e.g. unitvec(1)).
            let mut v = self.lookup(name)?;
            if v.data.len() == 1 {
                v.scale = None;
                return Ok(v);
            }
        } else if plot == self.current {
            if p.restricted_saves {
                self.lookup(name)?;
            }
            if let Some((_, values)) = p.accepted.columns.get(key) {
                let mut v = Vector::real(values.iter().map(|v| v.value).collect());
                v.scale = Some(p.accepted.scale.clone());
                return Ok(v);
            }
        }
        Err(UnknownVector(format!("{name} requires plot samples")).into())
    }
    pub(super) fn eval(&self, s: &str) -> Result<Vector> {
        Context::Plot(self).eval(s)
    }
    pub(super) fn eval_ac_operand(&self, s: &str) -> Result<Vector> {
        match Context::AcOperand(self).eval(s) {
            // An invalid intermediate must not be hidden by a reduction.
            // Mark this measurement unresolved and continue with the next.
            Err(e) if e.is::<super::NonFinite>() => Ok(Vector::scalar(f64::NAN)),
            result => result,
        }
    }
    pub(super) fn measurement_scalar(&self, s: &str) -> Result<f64> {
        // Preserve scalar expressions such as mean(vdd) and vdd[1].
        // Retry a waveform result with parameters ahead of probe aliases.
        let v = self.eval(s)?;
        if v.data.len() == 1 || self.plots[&self.current].params.is_empty() {
            return v.number();
        }
        drop(v);
        Context::Limit(self).eval(s)?.number()
    }
    fn lookup_limit(&self, name: &str) -> Result<Vector> {
        let p = &self.plots[&self.current];
        if let Some(v) = p
            .vector(name)
            .or_else(|| self.plots["const"].vars.get(name))
        {
            return Ok(v.clone());
        }
        if let Some(&x) = p.params.get(name) {
            return Ok(Vector::scalar(x));
        }
        self.lookup(name)
    }
    pub(super) fn scalar(&self, s: &str) -> Result<f64> {
        self.eval(s)?.number()
    }
    pub(super) fn list(&self, s: &str) -> Result<Vec<(String, Vector)>> {
        self.vector_list(s, false)
    }
    pub(super) fn vector_list(&self, s: &str, console: bool) -> Result<Vec<(String, Vector)>> {
        let mut items = vec![];
        let mut rest = s.trim();
        if rest.is_empty() {
            return Err("expected vector list".into());
        }
        while !rest.is_empty() {
            let lower = rest.to_ascii_lowercase();
            let mut parser = Parser {
                context: Context::Plot(self),
                s: &lower,
                depth: 0,
                before_colon: false,
                masked: false,
            };
            let result = parser.expr(0, true);
            let n = rest.len() - parser.s.len();
            match result {
                Err(e) if console && e.is::<UnknownVector>() => {
                    let _ = writeln!(std::io::stderr(), "warning: {e}");
                    if crate::outcome::json() {
                        crate::outcome::report().diagnostic(
                            "UNKNOWN_VECTOR",
                            "warning",
                            &e.to_string(),
                        );
                    }
                    // Only resume at a new operand, never inside a failed expression.
                    if parser.depth != 1
                        || parser
                            .s
                            .trim_start()
                            .starts_with(['+', '-', '*', '/', '%', '^', '['])
                    {
                        break;
                    }
                }
                other => items.push((rest[..n].trim().to_owned(), other?)),
            }
            rest = rest[n..].trim_start().trim_start_matches(',').trim_start();
        }
        Ok(items)
    }
}

// Parse inactive expressions to visit references without evaluating functions,
// allocating result vectors or assuming any particular signal values.
pub(crate) fn check_expression(s: &str, check: impl Fn(&str) -> Result<()>) -> Result<()> {
    Context::Check(&check).eval(s).map(drop)
}

pub(crate) fn check_vector_list(s: &str, check: impl Fn(&str) -> Result<()>) -> Result<()> {
    let mut parser = Parser {
        context: Context::Check(&check),
        s,
        depth: 0,
        before_colon: false,
        masked: false,
    };
    while !parser.s.is_empty() {
        parser.expr(0, false)?;
        parser.s = parser.s.trim_start().trim_start_matches(',').trim_start();
    }
    Ok(())
}

enum Context<'a> {
    Plot(&'a State),
    AcOperand(&'a State),
    Accepted(&'a State),
    Limit(&'a State),
    Check(&'a dyn Fn(&str) -> Result<()>),
}

impl Context<'_> {
    fn eval(self, s: &str) -> Result<Vector> {
        let active = !matches!(self, Self::Check(_));
        let s = s
            .trim()
            .trim_matches(['\'', '"', '{', '}'])
            .to_ascii_lowercase();
        let mut parser = Parser {
            context: self,
            s: &s,
            depth: 0,
            before_colon: false,
            masked: false,
        };
        let v = parser.expr(0, active)?;
        if !parser.s.trim().is_empty() {
            return Err(format!("unexpected expression suffix {}", parser.s).into());
        }
        Ok(v)
    }
}

// Check the call without evaluating it. In particular, deriv needs a real
// scale and vector(n) must not allocate a user-sized array during compat.
fn check_call(name: &str, arity: usize) -> Result<()> {
    match (name, arity) {
        // One argument reduces a vector. Further arguments fold elementwise.
        ("min" | "max", 1..) | ("if" | "limit", 3) => Ok(()),
        (_, 2) if core::binary(name).is_some() => Ok(()),
        (_, 1) if core::unary(name).is_some() => Ok(()),
        ("length" | "deriv" | "unitvec" | "vector" | "avg", 1) => Ok(()),
        ("mean" | "sum" | "minimum" | "maximum", 1) => Ok(()),
        ("conj" | "real" | "re" | "imag" | "im" | "mag" | "magnitude", 1) => Ok(()),
        ("db" | "db20" | "cph" | "ph" | "phase" | "arg", 1) => Ok(()),
        _ => Err(format!("unknown function {name} with {arity} argument(s)").into()),
    }
}

struct Parser<'a> {
    context: Context<'a>,
    s: &'a str,
    depth: u32,
    before_colon: bool,
    masked: bool,
}
impl Parser<'_> {
    fn units(&self) -> Units {
        match self.context {
            Context::Plot(state)
            | Context::AcOperand(state)
            | Context::Accepted(state)
            | Context::Limit(state) => state.units,
            Context::Check(_) => Units::Native,
        }
    }
    fn expect(&mut self, t: &str) -> Result<()> {
        if core::take(&mut self.s, t) {
            Ok(())
        } else {
            Err(format!("expected {t} near {}", self.s).into())
        }
    }
    fn expr(&mut self, min: u8, active: bool) -> Result<Vector> {
        self.depth += 1;
        if self.depth > 64 {
            return Err("control expression too deep".into());
        }
        let mut a = if let Some((op, prec)) = crate::expr::live_prefix(&mut self.s, min) {
            self.expr(prec, active)?.unary(op, self.units())?
        } else {
            self.atom(active)?
        };
        loop {
            // Only the finished real AC operand goes straight to the
            // accumulator. It accepts -inf for zero magnitude in dB alone.
            if matches!(self.context, Context::AcOperand(_))
                && self.depth == 1
                && self.s.trim().is_empty()
                && !a.complex
            {
                break;
            }
            // Check before indexing, comparing or reducing can hide a bad sample.
            if active && !self.masked {
                super::check_finite(&a)?;
            }
            if core::take(&mut self.s, "[") {
                let index = self.expr(0, active)?;
                self.expect("]")?;
                if !active {
                    continue;
                }
                let i = index.number()?;
                if i < 0. || i.fract() != 0. || i >= a.data.len() as f64 {
                    return Err(format!("invalid vector index {i}").into());
                }
                a.data = vec![a.data[i as usize]];
                a.scale = None;
                continue;
            }
            let Some((op, rhs_min)) = core::infix(&mut self.s, min, true) else {
                break;
            };
            // A decisive scalar masks the RHS values (0 && 1/0), but the
            // RHS still supplies the length and scale for broadcasting.
            let outer = self.masked;
            self.masked |= matches!(a.data.as_slice(), [z] if
                (op == "&&" && z.re == 0.) || (op == "||" && z.re != 0.));
            let b = self.expr(rhs_min, active)?;
            self.masked = outer;
            a = a.binary(op, b, self.units())?;
        }
        if min == 0 && core::take(&mut self.s, "?") {
            a = self.branches(a, ":", active)?;
        }
        self.depth -= 1;
        Ok(a)
    }
    fn branches(&mut self, test: Vector, separator: &str, active: bool) -> Result<Vector> {
        let selected = active && test.number()? != 0.;
        let outer = self.before_colon;
        self.before_colon |= separator == ":";
        let yes = self.expr(0, selected)?;
        self.before_colon = outer;
        self.expect(separator)?;
        let no = self.expr(0, active && !selected)?;
        Ok(if selected { yes } else { no })
    }
    fn atom(&mut self, active: bool) -> Result<Vector> {
        if core::take(&mut self.s, "(") {
            let v = self.expr(0, active)?;
            self.expect(")")?;
            return Ok(v);
        }
        let lookup = |name: &str| {
            match self.context {
                Context::Limit(state) if active => return state.lookup_limit(name),
                Context::Plot(state) | Context::AcOperand(state) if active => {
                    return state.lookup(name)
                }
                Context::Accepted(state) if active => return state.accepted_vector(name),
                Context::Check(check) => check(name)?,
                Context::Plot(_)
                | Context::AcOperand(_)
                | Context::Accepted(_)
                | Context::Limit(_) => (),
            }
            Ok(Vector::scalar(0.))
        };
        for axis in [
            "v-sweep",
            "i-sweep",
            "res-sweep",
            "temp-sweep",
            "param-sweep",
        ] {
            if core::take(&mut self.s, axis) {
                return lookup(axis);
            }
        }
        let s = self.s;
        let n = core::numeric_token_len(s);
        if n > 0 {
            let (literal, tail) = s.split_at(n);
            self.s = tail;
            return Ok(Vector::scalar(crate::expr::scalar(literal)?));
        }
        let mut end = s
            .bytes()
            .take_while(|c| {
                c.is_ascii_alphanumeric()
                    || b"_.#@".contains(c)
                    || (*c == b':' && !self.before_colon)
            })
            .count();
        if end == 0 {
            return Err(format!("expected expression near {s:?}").into());
        }
        if let Context::Plot(state) | Context::AcOperand(state) | Context::Limit(state) =
            self.context
        {
            end = state.measurement_end(s, end);
        }
        self.s = &s[end..];
        if s[..end].contains('@') && self.s.starts_with('[') {
            end += self.s.find(']').ok_or("missing device parameter")? + 1;
            self.s = &s[end..];
        }
        let name = &s[..end];
        if !core::take(&mut self.s, "(") {
            return lookup(name);
        }
        let (prefix, func) = name
            .rsplit_once('.')
            .map_or(("", name), |(p, f)| (&name[..p.len() + 1], f));
        if matches!(
            func,
            "v" | "i" | "vm" | "vp" | "ip" | "vi" | "ii" | "vr" | "ir" | "vdb" | "idb"
        ) {
            let (args, tail) = self
                .s
                .split_once(')')
                .ok_or("missing closing parenthesis")?;
            self.s = tail;
            let probe = |node: &str| {
                let v = lookup(&format!("{prefix}{}({node})", &func[..1]));
                if func == "vdb" {
                    v.or_else(|_| lookup(&format!("{prefix}{node}")))
                } else {
                    v
                }
            };
            let v = if let Some((a, b)) = args.split_once(',') {
                // A deck may save just the differential waveform. Its two
                // individual node voltages need not be present in the plot.
                let (a, b) = (probe_argument(a), probe_argument(b));
                lookup(&format!("{prefix}{}({a},{b})", &func[..1]))
                    .or_else(|_| probe(a)?.binary("-", probe(b)?, self.units()))?
            } else {
                probe(probe_argument(args))?
            };
            if func.len() == 1 {
                return Ok(v);
            }
            return v.unary(
                match &func[1..] {
                    "m" => "mag",
                    "p" => "ph",
                    "i" => "imag",
                    "r" => "real",
                    _ => "db",
                },
                self.units(),
            );
        }
        let first = self.expr(0, active)?;
        let result = if !active {
            let mut arity = 1;
            while core::take(&mut self.s, ",") {
                self.expr(0, active)?;
                arity += 1;
            }
            if matches!(self.context, Context::Check(_)) {
                check_call(name, arity)?;
            }
            Vector::scalar(0.)
        } else if !core::take(&mut self.s, ",") {
            first.unary(name, self.units())?
        } else if name == "if" {
            self.branches(first, ",", active)?
        } else if name == "limit" {
            let lo = self.expr(0, active)?.number()?;
            self.expect(",")?;
            let hi = self.expr(0, active)?.number()?;
            Vector::scalar(core::limit(first.number()?, lo, hi).ok_or("invalid limit bounds")?)
        } else {
            let mut v = first.binary(name, self.expr(0, active)?, self.units())?;
            while matches!(name, "min" | "max") && core::take(&mut self.s, ",") {
                v = v.binary(name, self.expr(0, active)?, self.units())?;
            }
            v
        };
        self.expect(")")?;
        Ok(result)
    }
}

#[test]
fn issue_1414_reject_non_finite_intermediate_results() -> Result<()> {
    let state = State::new(false, &[]);
    for text in [
        "max(ln(-0.5),-10)",
        "ln(-0.5)>-1",
        "min(1/0,3)",
        "1/(1/0)",
        "max(ln(vector(3)))",
        "if(1/0>0,1,2)",
    ] {
        check_expression(text, |_| Ok(()))?;
        let error = state.eval(text).err().expect(text);
        assert_eq!(error.to_string(), "non-finite control expression", "{text}");
    }
    assert_eq!(state.scalar("if(0,1/0,3)")?, 3.);
    assert_eq!(state.scalar("length(0&&vector(4))")?, 4.);
    assert_eq!(state.scalar("length(1||vector(4))")?, 4.);
    Ok(())
}

#[test]
fn checked_control_calls_match_evaluation() -> Result<()> {
    let state = State::new(false, &[]);
    let check = |s: &str| check_expression(s, |_| Ok(()));
    for (s, expected) in [
        ("min(vector(4))", 0.),
        ("max(vector(4))", 3.),
        ("min(5,2,4)", 2.),
        ("max(5,2,4)", 5.),
    ] {
        check(s)?;
        assert_eq!(state.scalar(s)?, expected, "{s}");
    }
    let unary = "length deriv avg mean sum minimum maximum conj real re imag im
                 mag magnitude db db20 cph ph phase arg log";
    for name in unary.split_whitespace() {
        let s = format!("{name}(unitvec(3))");
        check(&s)?;
        state.eval(&s)?;
    }
    let invalid = "min() max() minimum(1,2) maximum(1,2) vecmax(1) integ(1)
                   pow(1) sin(1,2) if(1,2) limit(1,2,3,4)";
    for s in invalid.split_whitespace() {
        assert!(check(s).is_err(), "checked {s}");
        assert!(state.eval(s).is_err(), "evaluated {s}");
    }
    Ok(())
}

#[test]
fn shared_scalar_expression_parity() -> Result<()> {
    use crate::expr::Expr;
    let control = State::new(true, &[]);
    assert_eq!(control.scalar("log(10)")?, 10_f64.ln());
    assert_eq!(control.scalar("log(10+0*j)")?, 10_f64.ln());
    assert_eq!(control.scalar("imag(log(j))")?, std::f64::consts::FRAC_PI_2);
    assert_eq!(control.scalar("log10(10)")?, 1.);
    let ln_e = format!("ln({})", std::f64::consts::E);
    assert_eq!(control.scalar(&ln_e)?, 1.);
    assert_eq!(control.scalar("2^-3^2")?, 1. / 512.);
    assert_eq!(Expr::parse("2^-3^2")?.constant_value()?, 1. / 64.);
    let cases = "
        nint(2.5) nint(-2.5) nint(3.5) nint(-0.5) round(2.5) round(-2.5)
        abs(-0) sgn(-0) sign(-2) int(-1.9) floor(-1.2) ceil(-1.2) sqrt(2)
        exp(.75) ln(2) log10(25) sin(.7) cos(.7) tan(.7) asin(.7)
        acos(.7) atan(.7) sinh(.7) cosh(.7) tanh(.7) atan2(0,0) atan2(-3,4)
        hypot(3,4) pow(-2,3) pwr(-2,3) pwrs(-4,.5) limit(4,-2,3)
        min(4,-1,0) max(-1,4,0) min(-0,0) max(0,-0) not(0) !1 !0
        -2^2 2**3^2 2^3**2 2^3^2 2**3**2 2^(3^2) +1+3*4-5/2
        -7%3 8%3*2 1<2 2<=2 1>2 2>=2 1==2 2!=2 1==2<3 1||0&&0
        0?1:1?2:3 if(0,1/0,3) 1?2:limit(0,2,1) 0&&1/0 1||1/0
        1e-325T 1g 1MeGOhm 1k 1M 3mil 1e-319mil 1.5uF 3n 3000pS 1F
        1ampere+2e-3k-1V -0mil .25E+2mV";
    for text in cases.split_whitespace().chain([ln_e.as_str()]) {
        check_expression(text, |_| Ok(()))?;
        // Strip CLI units and convert mils, keeping native solver scales intact.
        let literal = crate::expr::normalize_literals(text, true)?;
        let deck = zams_solve::parse_spice_str(&format!("parity\n.param x={{{literal}}}"), None)?;
        let bits = deck.parameters["x"].to_bits();
        let cli = Expr::parse(text)?.constant_value()?;
        assert_eq!(cli.to_bits(), bits, "CLI {text}");
        assert_eq!(control.scalar(text)?.to_bits(), bits, "control {text}");
    }
    Ok(())
}

#[test]
fn issue_1415_atan2_obeys_angle_units() -> Result<()> {
    let mut state = State::new(false, &[]);
    for units in [Units::Degrees, Units::Radians, Units::Native] {
        state.units = units;
        assert_eq!(state.scalar("atan2(1,1)")?, state.scalar("atan(1)")?);
        assert!((state.scalar("tan(atan2(1,1))")? - 1.).abs() < 1e-14);
        let angles = state.eval("atan2(vector(2),-1)")?;
        let expected = if units == Units::Degrees {
            135.
        } else {
            3. * std::f64::consts::FRAC_PI_4
        };
        assert_eq!(angles.data[1].re, expected);
    }
    Ok(())
}

#[test]
fn nint_and_round_differ_on_halfway_values() -> Result<()> {
    let state = State::new(false, &[]);
    assert_eq!(state.scalar("nint(2.5)")?, 2.);
    assert_eq!(state.scalar("round(2.5)")?, 3.);
    Ok(())
}
