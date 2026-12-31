//! Compile scalar, rail-normalized connectmodules once. The solver owns
//! transitions and hysteresis, so rollback needs no extra behavioral state.
use super::{BTreeMap, Electrical, Result, Supply};
use std::path::Path;
use zams_solve::Logic;
use zams_vams::{
    AccessKind, AnalogStmt, BinaryOp, BranchAccess, ConnectModuleDecl, Expr, NumericKind,
    ParameterValues, PortDir, TopItem,
};

#[derive(Clone, Copy, Default)]
pub(in crate::cosim) enum Transfer {
    #[default]
    Direct,
    Invert,
}

impl Transfer {
    pub(in crate::cosim) fn apply(self, bit: Logic) -> Logic {
        match (self, bit) {
            (Self::Invert, Logic::Low) => Logic::High,
            (Self::Invert, Logic::High) => Logic::Low,
            _ => bit, // X contention and Z release retain the standard IE semantics.
        }
    }

    fn compile(low: f64, high: f64) -> Result<Self> {
        match (low, high) {
            (0., 1.) => Ok(Self::Direct),
            (1., 0.) => Ok(Self::Invert),
            _ => Err("expected complementary normalized rail values 0 and 1".into()),
        }
    }
}

pub(super) struct Behavior {
    vss: f64,
    vsup: Option<f64>,
    kind: Kind,
}

enum Kind {
    Drive {
        transfer: Transfer,
        times: Option<[f64; 2]>,
        resistance: [Option<f64>; 3],
    },
    Sense {
        transfer: Transfer,
        ratios: [f64; 2],
        trips: [f64; 2],
        strict: [bool; 2],
    },
}

pub(super) fn load(
    dir: &Path,
    files: Vec<String>,
    key: &mut String,
) -> Result<BTreeMap<String, Behavior>> {
    let mut modules = BTreeMap::new();
    for file in files {
        let path = dir.join(file);
        let src = crate::source_text::read_bounded_regular_string(
            &path,
            crate::source_text::MAX_CONFIG_BYTES,
        )
        .map_err(|e| format!("{}: {e}", path.display()))?;
        let ast =
            zams_vams::parse_vams(&src).map_err(|ds| crate::deck::vams_diagnostics(&path, ds))?;
        key.push('\0');
        key.push_str(&crate::compile::digest(src.as_bytes())?);
        for item in ast.items {
            if let TopItem::ConnectModule(cm) = item {
                let behavior = compile(&cm)
                    .map_err(|e| format!("{}: connectmodule {}: {e}", path.display(), cm.name))?;
                if modules.insert(cm.name.clone(), behavior).is_some() {
                    return Err(format!("duplicate connectmodule {}", cm.name).into());
                }
            }
        }
    }
    Ok(modules)
}

impl Behavior {
    pub(super) fn bind(&self, e: &mut Electrical, sense: Option<bool>) -> Result<()> {
        // Both directions use the module's nominal rails before the map,
        // rule and pin overrides. Without a high rail, retain the IE supply.
        if let Some(high) = self.vsup {
            e.set_vdd("", Some(high));
        }
        if sense == Some(true) && self.vss != 0. && matches!(e.supply, Some(Supply::Volts(_))) {
            return Err("fixed supply requires vss=0".into());
        }
        match (&self.kind, sense) {
            (
                Kind::Drive {
                    transfer,
                    times,
                    resistance: [hi, lo, z],
                },
                Some(false),
            ) => {
                e.fixed_return = self.vss;
                let model = &mut e.ie.model;
                model.rhi = hi.unwrap_or(model.rhi);
                model.rlo = lo.unwrap_or(model.rlo);
                model.rz = z.unwrap_or(model.rz);
                e.transfer = *transfer;
                if let Some([rise, fall]) = times {
                    e.ie.rise = *rise;
                    e.ie.fall = *fall;
                }
            }
            (
                Kind::Sense {
                    transfer,
                    ratios,
                    trips,
                    strict,
                },
                Some(true),
            ) => {
                e.transfer = *transfer;
                let mut limits = *ratios;
                if strict[0] == strict[1] {
                    e.strict_thresholds = strict[0];
                } else {
                    // The solver has one symmetric guard margin. For a single
                    // strict edge, start one voltage ULP past the literal trip.
                    let Some(Supply::Volts(high)) = e.supply else {
                        return Err("mixed comparator equality requires a fixed vsup".into());
                    };
                    // The final mapped return must preserve this one-ULP shift.
                    e.mixed_thresholds = true;
                    let i = usize::from(strict[1]);
                    // Literal trips use the module's voltage reference. A
                    // ratio scaled to the IE supply is relative to ground.
                    let (trip, vss) = if self.vsup.is_some() {
                        (trips[i], self.vss)
                    } else {
                        (limits[i] * high, 0.)
                    };
                    let limit = if i == 0 {
                        trip.next_down()
                    } else {
                        trip.next_up()
                    };
                    limits[i] = threshold_ratio(limit, vss, high - vss, i == 1)?;
                }
                [e.ie.model.low_ratio, e.ie.model.high_ratio] = limits;
            }
            _ => return Err("connectmodule direction or discipline mismatch".into()),
        }
        Ok(())
    }
}

// Some voltages lie between the products of two adjacent ratios. Round
// toward the side that preserves the guard's decision at the literal trip.
fn threshold_ratio(trip: f64, vss: f64, span: f64, round_up: bool) -> Result<f64> {
    let mut ratio = (trip - vss) / span;
    let level = vss + ratio * span;
    if round_up && level < trip {
        ratio = ratio.next_up();
    } else if !round_up && level > trip {
        ratio = ratio.next_down();
    }
    let allowed = if round_up {
        trip..=trip.next_up()
    } else {
        trip.next_down()..=trip
    };
    if !(0.0..=1.0).contains(&ratio) || !allowed.contains(&(vss + ratio * span)) {
        return Err(format!("cannot represent comparator equality at {trip} V").into());
    }
    Ok(ratio)
}

fn voltage(access: &BranchAccess, node: &str) -> bool {
    access.kind == AccessKind::Voltage && access.p == node && access.n.is_none()
}

fn statements(stmt: &AnalogStmt) -> &[AnalogStmt] {
    match stmt {
        AnalogStmt::Block { stmts, .. } => stmts,
        _ => std::slice::from_ref(stmt),
    }
}

fn compile(cm: &ConnectModuleDecl) -> Result<Behavior> {
    if !cm.assignments.is_empty() {
        return Err("continuous assignments are unsupported in behavioral connectmodules".into());
    }
    let ([a, b], [block]) = (cm.ports.as_slice(), cm.analog_blocks.as_slice()) else {
        return Err("require two scalar ports and one analog block".into());
    };
    let (input, output) = if a.dir == Some(PortDir::Input) {
        (a, b)
    } else {
        (b, a)
    };
    if input.dir != Some(PortDir::Input)
        || output.dir != Some(PortDir::Output)
        || input.bit_range.is_some()
        || output.bit_range.is_some()
        || input.name == output.name
        || !cm.branches.is_empty()
        || !cm.nets.is_empty()
    {
        return Err("require one scalar input and output without internal nodes".into());
    }
    let params = ParameterValues::from_defaults(&cm.params).map_err(|e| e.to_string())?;
    let constant = |expr: &Expr| params.evaluate(expr).map_err(|e| e.to_string());
    let parameter = |name: &str| {
        cm.params
            .iter()
            .find(|p| p.name == name)
            .map(|p| constant(&Expr::Ident(p.name.clone(), p.span)))
            .transpose()
    };
    // Nominal voltages describe the same ratios on live or fixed IE rails.
    let vss = parameter("vss")?.unwrap_or(0.);
    // The 1 V normalization below is only for compiling the transfer.
    let vsup = parameter("vsup")?.or(parameter("vdd")?);
    let span = vsup.unwrap_or(1.) - vss;
    if !span.is_finite() || span <= 0. {
        return Err("require a positive finite nominal supply span".into());
    }
    let ratio = |voltage: f64| (voltage - vss) / span;
    let kind = match (input.discipline.as_deref(), output.discipline.as_deref()) {
        (Some("logic"), Some("electrical")) => {
            let [AnalogStmt::Contribute { lhs, rhs, .. }] = statements(&block.body) else {
                return Err("expected a single voltage contribution".into());
            };
            if !voltage(lhs, &output.name) {
                return Err("expected V(output) contribution".into());
            }
            let (expr, times) = match rhs {
                Expr::Call { name, args, .. } if name == "transition" => {
                    let [expr, delay, rise, rest @ ..] = args.as_slice() else {
                        return Err("expected transition(value,0,rise[,fall])".into());
                    };
                    let rise = constant(rise)?;
                    let fall = rest.first().map(constant).transpose()?.unwrap_or(rise);
                    if rest.len() > 1 || constant(delay)? != 0. || rise < 0. || fall < 0. {
                        return Err("require zero delay and nonnegative rise/fall".into());
                    }
                    (expr, Some([rise, fall]))
                }
                _ => (rhs, None),
            };
            let eval = |bit| {
                params
                    .with_variable(&input.name, bit, NumericKind::Integer, input.span)
                    .and_then(|env| env.evaluate(expr))
                    .map_err(|e| e.to_string())
            };
            let resistance = |name: &str| -> Result<Option<f64>> {
                let Some(r) = parameter(name)? else {
                    return Ok(None);
                };
                if r <= 0. || !r.recip().is_finite() {
                    return Err(format!("invalid {name} resistance").into());
                }
                Ok(Some(r))
            };
            let rout = resistance("rout")?.or(resistance("r_on")?);
            Kind::Drive {
                transfer: Transfer::compile(ratio(eval(0.)?), ratio(eval(1.)?))?,
                times,
                resistance: [
                    resistance("rhi")?.or(rout),
                    resistance("rlo")?.or(rout),
                    resistance("rz")?.or(resistance("r_off")?),
                ],
            }
        }
        (Some("electrical"), Some("logic")) => {
            // Two independent guards hold the last output inside the band.
            let mut levels = [None; 2];
            for stmt in statements(&block.body) {
                let AnalogStmt::If {
                    cond: Expr::Binary { lhs, op, rhs, .. },
                    then_branch,
                    else_branch: None,
                    ..
                } = stmt
                else {
                    return Err("expected low and high threshold if statements".into());
                };
                let [AnalogStmt::Assign {
                    lhs: target,
                    rhs: value,
                    ..
                }] = statements(then_branch)
                else {
                    return Err("expected logic assignment".into());
                };
                if target != &output.name
                    || !matches!(lhs.as_ref(), Expr::Branch(v) if voltage(v, &input.name))
                {
                    return Err("expected V(input) comparison driving output".into());
                }
                let (index, strict) = match op {
                    BinaryOp::Lt => (0, true),
                    BinaryOp::Le => (0, false),
                    BinaryOp::Gt => (1, true),
                    BinaryOp::Ge => (1, false),
                    _ => return Err("expected <, <=, > or >= threshold".into()),
                };
                if levels[index]
                    .replace((constant(rhs)?, constant(value)?, strict))
                    .is_some()
                {
                    return Err("duplicate receiver threshold".into());
                }
            }
            let [Some((lo, l, lt)), Some((hi, h, gt))] = levels else {
                return Err("missing receiver threshold".into());
            };
            if !(vss <= lo && lo < hi && hi <= vsup.unwrap_or(1.)) {
                return Err(
                    "invalid normalized thresholds (expected vss <= low < high <= vsup)".into(),
                );
            }
            // Round up for <= and >, down for < and >=.
            let low = threshold_ratio(lo, vss, span, !lt)?;
            let high = threshold_ratio(hi, vss, span, gt)?;
            if low >= high {
                return Err("invalid normalized thresholds".into());
            }
            Kind::Sense {
                transfer: Transfer::compile(l, h)?,
                ratios: [low, high],
                trips: [lo, hi],
                strict: [lt, gt],
            }
        }
        _ => return Err("expected logic and electrical disciplines".into()),
    };
    Ok(Behavior { vss, vsup, kind })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{cosim::map::Map, Scratch};

    #[test]
    fn module_selection_and_ie_overrides_are_independent_per_pin() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("cells.vams");
        let src = "
            connectmodule inv(input logic d, output electrical a);
                parameter real rout = 90;
                analog V(a) <+ transition(1-d,0,2e-12,3e-12);
            endconnectmodule
            connectmodule buf1(input logic d, output electrical a);
                analog V(a) <+ d;
            endconnectmodule
            connectmodule sense(input electrical a, output logic q);
                analog begin
                    if (V(a) > 0.85) q = 1;
                    if (V(a) < 0.15) q = 0;
                end
            endconnectmodule";
        std::fs::write(&path, src)?;
        let json = r#"{"schema_version":3,"structure":{
            "connectmodules":["cells.vams"],
            "rules":{"out":{"connectmodule":"inv","rhi":60,"trise_ps":5}},"settings":{ "rhi":75},"ports":{
            "d2a":[{"port":"a","node":"p","rule":"out","rhi":40,"trise_ps":0},
                   {"port":"b","node":"r","rule":"out","connectmodule":"buf1"}],
            "a2d":[{"port":"q","node":"p","connectmodule":"sense","low_ratio":0.25}]
        }}}"#;
        let map = Map::parse_at(json, &dir.0)?;
        let a = &map.d2a[0].electrical;
        assert_eq!((a.ie.model.rhi, a.ie.model.rlo), (40., 90.));
        assert_eq!((a.ie.rise, a.ie.fall), (0., 3e-12));
        assert_eq!(a.transfer.apply(Logic::Low), Logic::High);
        for bit in [Logic::X, Logic::Z] {
            assert_eq!(a.transfer.apply(bit), bit);
        }
        let b = &map.d2a[1].electrical;
        assert_eq!(b.transfer.apply(Logic::Low), Logic::Low);
        assert_eq!(
            (b.ie.model.rhi, b.ie.model.rlo),
            (60., super::super::IeParams::default().model.rlo)
        );
        assert_eq!((b.ie.rise, b.ie.fall), (5. * crate::PS, 0.));
        let rx = map.a2d[0].electrical.ie.model;
        assert_eq!((rx.low_ratio, rx.high_ratio), (0.25, 0.85));
        std::fs::write(path, src.replace("1-d", "d"))?;
        assert_ne!(map.source, Map::parse_at(json, &dir.0)?.source);
        Ok(())
    }

    #[test]
    fn drive_resistance_aliases_follow_ie_card_precedence() -> Result<()> {
        let dir = Scratch::new()?;
        let json = r#"{"schema_version":3,"structure":{"connectmodules":["tx.vams"],
            "ports":{"d2a":[{"port":"q","node":"q","connectmodule":"tx"}]}}}"#;
        for (extra, expected) in [
            ("", (1000., 1000., 2e9)),
            (", rout=200, rhi=300, rz=1e8", (300., 200., 1e8)),
        ] {
            std::fs::write(
                dir.0.join("tx.vams"),
                format!(
                    "connectmodule tx(input logic d, output electrical a);
                 parameter real r_on=1000, r_off=2e9{extra};
                 analog V(a) <+ d;
                 endconnectmodule"
                ),
            )?;
            let map = Map::parse_at(json, &dir.0)?;
            let model = &map.d2a[0].electrical.ie.model;
            assert_eq!((model.rhi, model.rlo, model.rz), expected);
        }
        Ok(())
    }

    #[test]
    fn invalid_modules_never_fall_back_to_builtin() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("cells.vams");
        let json = r#"{"schema_version":3,"structure":{"connectmodules":["cells.vams"],"ports":{"a2d":[{"port":"q","node":"p","connectmodule":"tx"}]}}}"#;
        for (body, reason) in [
            ("V(a) <+ d;", "direction"),
            ("V(a) <+ d; assign a = d;", "continuous assignments"),
            ("I(a) <+ d;", "V(output)"),
            ("V(a) <+ transition(d,1e-12,0);", "zero delay"),
            ("V(a) <+ 0.5;", "complementary"),
        ] {
            std::fs::write(&path, format!("connectmodule tx(input logic d, output electrical a); analog {body} endconnectmodule"))?;
            let err = Map::parse_at(json, &dir.0).err().unwrap().to_string();
            assert!(err.contains(reason), "{err}");
        }
        Ok(())
    }
}
