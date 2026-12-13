//! Electrical parameters of an elaborated logic connectmodule.
//!
//! | Resolved bit | Pull-up Gp | Pull-down Gn |
//! |---|---:|---:|
//! | 1 | s1 / (6 Rhi) | 0 |
//! | 0 | 0 | s0 / (6 Rlo) |
//! | X with drive | s1 / (6 Rhi) | s0 / (6 Rlo) |
//! | Z or undriven X | 0 | 1 / Rz |
use crate::ast::{ConnectModuleDecl, Diagnostic, Expr, NumericKind, ParamDecl, PortDir};
use crate::typed::constant::{fold_constant, Parameters};
use std::collections::BTreeMap;
use zams_api::AmsValue;

// Use the same built-in domain names for endpoints, rules and bridge ports.
pub(crate) fn canonical_discipline(name: &str) -> &str {
    match name {
        "wire" | "reg" => "logic",
        "norton_t" => "norton",
        "real" => "wreal",
        _ => name,
    }
}

impl ConnectModuleDecl {
    pub(crate) fn bidirectional(&self, from: &str, to: &str) -> bool {
        // A bridge can also have input-only supply or enable ports.
        [from, to].into_iter().all(|disc| {
            self.ports.iter().any(|p| {
                p.dir == Some(PortDir::Inout)
                    && p.discipline.as_deref().map(canonical_discipline)
                        == Some(canonical_discipline(disc))
            })
        })
    }
}

// Lint and insertion must use the same parameter environment. A rule can
// override an early parameter on which later defaults (e.g. thresholds) depend.
pub(crate) fn parameters(
    declarations: &[ParamDecl],
    overrides: &[(String, Expr)],
) -> Result<BTreeMap<String, f64>, Diagnostic> {
    let mut values = Parameters::new();
    let evaluate = |name: &str, ty: Option<&str>, expr: &Expr, values: &Parameters| {
        let mut number = fold_constant(expr, values).map_err(|span| {
            Diagnostic::error(
                "VAMS-L004",
                span,
                format!("cannot resolve connectmodule parameter '{name}'"),
            )
        })?;
        // Only explicit types survive an override. An untyped parameter
        // inherits the numeric kind of its final expression.
        number.kind = match ty {
            Some("integer") => NumericKind::Integer,
            Some("real") => NumericKind::Real,
            _ => number.kind,
        };
        Ok::<_, Diagnostic>(number)
    };
    for p in declarations {
        let number = evaluate(&p.name, p.ty.as_deref(), &p.default, &values)?;
        values.insert(p.name.clone(), number);
    }
    for (name, expr) in overrides {
        let ty = declarations
            .iter()
            .find(|p| p.name == *name)
            .and_then(|p| p.ty.as_deref());
        let number = evaluate(name, ty, expr, &values)?;
        if ty == Some("integer") && number.value.fract() != 0. {
            return Err(Diagnostic::error(
                "VAMS-ELAB007",
                expr.span(),
                format!("override for parameter {name} must be an integer"),
            ));
        }
        values.insert(name.clone(), number);
    }
    // Overrides can refer to defaults, so apply them before re-evaluating
    // dependent declarations in source order.
    if !overrides.is_empty() {
        for p in declarations {
            if !overrides.iter().any(|(name, _)| *name == p.name) {
                let number = evaluate(&p.name, p.ty.as_deref(), &p.default, &values)?;
                values.insert(p.name.clone(), number);
            }
        }
    }
    Ok(values.into_iter().map(|(k, v)| (k, v.value)).collect())
}

/// Resistances in ohms and Schmitt thresholds as fractions of the live rail span.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LogicConnectModule {
    pub rhi: f64,
    pub rlo: f64,
    pub rz: f64,
    pub low_ratio: f64,
    pub high_ratio: f64,
}

impl Default for LogicConnectModule {
    fn default() -> Self {
        Self {
            rhi: 50.,
            rlo: 50.,
            rz: 1e9,
            low_ratio: 1. / 3.,
            high_ratio: 2. / 3.,
        }
    }
}

impl LogicConnectModule {
    /// Source thresholds are absolute voltages at nominal supply, including VSS.
    pub(crate) fn from_params(params: &BTreeMap<String, f64>) -> Option<Self> {
        let get = |name: &str, default| params.get(name).copied().unwrap_or(default);
        let model = LogicConnectModule::default();
        let rout = get("rout", model.rhi);
        let vss = get("vss", 0.);
        let span = get("vsup", get("vdd", 1.8)) - vss;
        let ratio = |name: &str, default| params.get(name).map_or(default, |v| (v - vss) / span);
        let model = LogicConnectModule {
            rhi: get("rhi", rout),
            rlo: get("rlo", rout),
            rz: get("rz", model.rz),
            low_ratio: ratio("vtlo", model.low_ratio),
            high_ratio: ratio("vthi", model.high_ratio),
        };
        if !span.is_finite()
            || span <= 0.
            || ![model.rhi, model.rlo, model.rz]
                .into_iter()
                .all(|r| r.is_finite() && r > 0. && r.recip().is_finite())
            || !model.low_ratio.is_finite()
            || !model.high_ratio.is_finite()
            || model.low_ratio >= model.high_ratio
        {
            return None;
        }
        Some(model)
    }
}

/// Drive strengths for the two Norton branches. An undriven pin starts released.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RailDrive {
    Released,
    Driven { up: u8, down: u8 },
}

impl RailDrive {
    /// Decode a resolved bit from the ABI's val/xz planes. Signed strength
    /// intervals preserve both ends of contention. Positive legacy (s0,s1)
    /// pairs and omitted strengths follow the scalar solver convention.
    pub fn from_bit(val: bool, xz: bool, strength: (i8, i8)) -> Self {
        if xz && (val || strength == (0, 0)) {
            return Self::Released;
        }
        let (lo, hi) = strength;
        let down = if lo < 0 || hi < 0 {
            lo.min(0).unsigned_abs()
        } else {
            lo as u8
        };
        Self::Driven {
            up: if val || xz { hi.clamp(0, 7) as u8 } else { 0 },
            down: if !val { down.min(7) } else { 0 },
        }
    }

    /// [Gp, Gn] in siemens. With known rails the pad Norton equivalent is
    /// g = Gp + Gn, j = Gp*VDD + Gn*VSS. Finite rails require both branches.
    pub fn conductances(self, model: &LogicConnectModule) -> [f64; 2] {
        match self {
            Self::Released => [0., model.rz.recip()],
            Self::Driven { up, down } => [
                f64::from(up) / (6. * model.rhi),
                f64::from(down) / (6. * model.rlo),
            ],
        }
    }

    /// One-port equivalent when the rail voltages are supplied by the caller.
    pub fn norton(self, model: &LogicConnectModule, vdd: f64, vss: f64) -> AmsValue {
        let [gp, gn] = self.conductances(model);
        AmsValue::norton(gp + gn, gp * vdd + gn * vss)
    }
}

#[cfg(test)]
mod tests {
    use crate::compile_vams;

    const SOURCE: &str = "
        discipline analog_wire; potential Voltage; flow Current; enddiscipline
        connectmodule driver(input logic bit_in, output electrical pad);
            parameter real rout=50, rhi=rout, vdd=1.8, vthi=0.7*vdd;
            localparam real rsum=rhi+rout;
        endconnectmodule
        connectrules config_rules;
            connect driver #(.vdd(3), .rout(20)) (logic, electrical);
        endconnectrules
        module digital(output logic b); endmodule
        module top; analog_wire net_a; digital u(net_a); endmodule";

    #[test]
    fn nature_bindings_infer_continuous_domain_and_rules_recompute_defaults() {
        for binding in [
            "potential Voltage; flow Current;",
            "potential Voltage;",
            "flow Current;",
        ] {
            let src = SOURCE.replace("potential Voltage; flow Current;", binding);
            let result = compile_vams(&src, &Default::default()).unwrap();
            let [cm] = result.inserted_connectmodules.as_slice() else {
                panic!("expected one crossing for {binding}");
            };
            assert_eq!(cm.connectmodule, "driver");
            assert_eq!(cm.params["rhi"], 20.);
            assert_eq!(cm.params["rsum"], 40.);
            assert!((cm.params["vthi"] - 2.1).abs() < 1e-12);
            let model = cm.logic_model.unwrap();
            assert_eq!(model.rhi, 20.);
            assert!((model.high_ratio - 0.7).abs() < 1e-12);
        }
    }

    #[test]
    fn connectmodule_header_overrides_propagate_inferred_numeric_kinds() {
        let src = "connectmodule drive #(parameter rout=50, rhi=rout,
                      parameter real rlo=rhi/2, vdd=2)(input logic d, output electrical a);
                   endconnectmodule
                   connectrules rules; connect drive #(.rout(5.0)) (logic, electrical); endconnectrules
                   module bit_source(output logic d); endmodule
                   module top; electrical a; bit_source u(a); endmodule";
        for (value, half) in [("5.0", 2.5), ("5", 2.)] {
            let src = src.replace("5.0", value);
            let result = compile_vams(&src, &Default::default()).unwrap();
            let model = result.inserted_connectmodules[0].logic_model.unwrap();
            assert_eq!((model.rhi, model.rlo), (5., half));
        }
    }

    #[test]
    fn integer_parameter_rejects_fractional_override() {
        let src = SOURCE
            .replace(
                "parameter real rout=50,",
                "parameter integer rout=50; parameter real",
            )
            .replace(".rout(20)", ".rout(5.9)");
        let errors = compile_vams(&src, &Default::default()).unwrap_err();
        let d = &errors[0];
        assert_eq!(d.code, "VAMS-ELAB007");
        assert!(
            d.message.contains("rout") && d.message.contains("integer"),
            "{d}"
        );
        assert_eq!(&src[d.span.start..d.span.end], "5.9");
        let ok = compile_vams(&src.replace("5.9", "5.0"), &Default::default()).unwrap();
        assert_eq!(ok.inserted_connectmodules[0].params["rhi"], 5.);
    }

    #[test]
    fn invalid_rule_overrides_point_to_the_offending_value() {
        for (name, reason) in [
            ("rout_typo", "unknown parameter override"),
            ("vdd", "duplicate parameter override"),
            ("rsum", "cannot override localparam"),
        ] {
            let src = SOURCE.replace(".rout(20)", &format!(".{name}(20)"));
            let errors = compile_vams(&src, &Default::default()).unwrap_err();
            let d = &errors[0];
            assert_eq!(d.code, "VAMS-ELAB007");
            assert!(d.message.contains(&format!("{reason} {name}")), "{d}");
            assert_eq!(&src[d.span.start..d.span.end], "20");
        }
    }
}
