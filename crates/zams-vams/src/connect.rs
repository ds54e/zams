//! Electrical parameters of an elaborated logic connectmodule.
//!
//! | Resolved bit | Pull-up Gp | Pull-down Gn |
//! |---|---:|---:|
//! | 1 | s1 / (6 Rhi) | 0 |
//! | 0 | 0 | s0 / (6 Rlo) |
//! | X with drive | s1 / (6 Rhi) | s0 / (6 Rlo) |
//! | Z or undriven X | 0 | 1 / Rz |
use crate::ast::{
    ConnectModuleDecl, ConnectRule, ConnectRulesDecl, Diagnostic, Expr, PortDecl, PortDir, Span,
};
use crate::elab::Disciplines;
use crate::lint::ConnectModuleSymbols;
use crate::typed::constant::{fold_constant, Parameters};
use std::collections::BTreeMap;
use std::fmt::Write as _;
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

impl Disciplines<'_> {
    // Generic bridge ports and rules may also stand for specialized
    // disciplines, even if only one electrical nature is bound.
    pub(crate) fn compatible(&self, a: &str, b: &str) -> bool {
        self.same_discipline(a, b)
            || match (canonical_discipline(a), canonical_discipline(b)) {
                ("logic", d) | (d, "logic") => self.is_logic(d),
                ("electrical", d) | (d, "electrical") => self.is_electrical(d),
                _ => false,
            }
    }
}

impl ConnectRulesDecl {
    // Keep the same priority as insertion. Locations distinguish repeated
    // rules for the same module and pair with different overrides.
    pub(crate) fn candidate_rules(&self) -> String {
        let mut list = String::new();
        for rule in &self.rules {
            if let ConnectRule::Connect {
                module_name,
                from_discipline,
                to_discipline,
                span,
                ..
            } = rule
            {
                if !list.is_empty() {
                    list.push_str(", ");
                }
                let _ = write!(
                    list,
                    "{module_name} ({from_discipline} -> {to_discipline}) at {span}"
                );
            }
        }
        if list.is_empty() {
            list.push_str("none");
        }
        format!("candidate rules in '{}': {list}", self.name)
    }
}

impl ConnectModuleDecl {
    pub(crate) fn rule_mismatch(
        &self,
        disciplines: &Disciplines<'_>,
        (from, from_span): (&str, Span),
        (to, to_span): (&str, Span),
    ) -> Option<(Span, &'static str)> {
        // A parameter-only model has no signature to check. Don't cascade
        // an unknown port discipline into a second error at every rule.
        if self.ports.is_empty()
            || self.ports.iter().any(|p| {
                p.discipline
                    .as_deref()
                    .is_some_and(|d| !disciplines.contains(d))
            })
        {
            return None;
        }
        let accepts = |port: &PortDecl, disc| {
            port.discipline
                .as_deref()
                .is_none_or(|d| disciplines.compatible(d, disc))
        };
        // Ports may be reordered and a bridge can have additional inputs.
        // An inout may serve either end, but cannot serve both at once.
        let mut mismatch = (from_span, "source");
        for source in &self.ports {
            if source.endpoint_dir() == Some(PortDir::Output) || !accepts(source, from) {
                continue;
            }
            mismatch = (to_span, "destination");
            if self.ports.iter().any(|sink| {
                sink.name != source.name
                    && sink.endpoint_dir() != Some(PortDir::Input)
                    && accepts(sink, to)
            }) {
                return None;
            }
        }
        Some(mismatch)
    }

    pub(crate) fn port_signature(&self) -> String {
        self.ports
            .iter()
            .map(|p| {
                format!(
                    "{} '{}' on {} at {}",
                    p.endpoint_dir().unwrap_or(PortDir::Inout),
                    p.discipline.as_deref().unwrap_or("untyped"),
                    p.name,
                    p.discipline_location()
                )
            })
            .collect::<Vec<_>>()
            .join(", ")
    }

    pub(crate) fn bidirectional_by(
        &self,
        from: &str,
        to: &str,
        matches: impl Fn(&str, &str) -> bool,
    ) -> bool {
        // A bridge can also have input-only supply or enable ports.
        [from, to].into_iter().all(|disc| {
            self.ports.iter().any(|p| {
                p.endpoint_dir() == Some(PortDir::Inout)
                    && p.discipline
                        .as_deref()
                        .is_some_and(|name| matches(name, disc))
            })
        })
    }
}

// Lint and insertion must use the same parameter environment. A rule can
// override an early parameter on which later defaults (e.g. thresholds) depend.
pub(crate) fn parameters(
    module: Option<&ConnectModuleSymbols<'_>>,
    overrides: &[(String, Expr)],
) -> Result<BTreeMap<String, f64>, Diagnostic> {
    let mut values = Parameters::new();
    let evaluate = |name: &str, ty: Option<&str>, expr: &Expr, values: &Parameters| {
        let number = fold_constant(expr, values).map_err(|err| {
            err.diagnostic(
                if ty == Some("integer") {
                    "VAMS-ELAB007"
                } else {
                    "VAMS-L004"
                },
                format!("cannot resolve connectmodule parameter '{name}'"),
            )
        })?;
        number.declared(ty, name, expr.span())
    };
    let declarations = module.map_or(&[][..], |cm| cm.decl.params.as_slice());
    for p in declarations {
        let number = evaluate(&p.name, p.ty.as_deref(), &p.default, &values)?;
        values.insert(p.name.clone(), number);
    }
    let mut explicit = BTreeMap::new();
    for (index, (name, expr)) in overrides.iter().enumerate() {
        let ty = module
            .and_then(|cm| cm.params.get(name.as_str()))
            .and_then(|p| p.ty.as_deref());
        let number = evaluate(name, ty, expr, &values)?;
        values.insert(name.clone(), number);
        explicit.entry(name.as_str()).or_insert(expr.span());
        // Later overrides may read a default derived from this one. Refresh
        // the dependency chain now, preserving all explicit values so far.
        for p in declarations {
            if explicit.contains_key(p.name.as_str()) {
                continue;
            }
            match evaluate(&p.name, p.ty.as_deref(), &p.default, &values) {
                Ok(number) => {
                    values.insert(p.name.clone(), number);
                }
                // A later override can replace or repair an invalid default.
                Err(_) if index + 1 < overrides.len() => {
                    values.remove(&p.name);
                }
                Err(d) => return Err(d),
            }
        }
    }
    // Check the final environment after dependent defaults have been refreshed.
    for p in declarations {
        let span = explicit.get(p.name.as_str()).copied();
        p.check_constraints(values[&p.name].value, &values, "VAMS-ELAB007", span)?;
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
            || !(0.0..=1.0).contains(&model.low_ratio)
            || !(0.0..=1.0).contains(&model.high_ratio)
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
    fn missing_selector_lists_blocks_at_their_declarations() {
        let src = "connectrules z; endconnectrules\n  connectrules a; endconnectrules\nmodule top; endmodule";
        let opts = crate::ElaborateOptions {
            connectrules: Some("missing".into()),
            ..Default::default()
        };
        let errors = compile_vams(src, &opts).unwrap_err();
        assert_eq!(errors[0].code, "VAMS-ELAB010");
        assert_eq!(
            errors[0].span,
            crate::Span::new(1, 1, 0, "connectrules".len())
        );
        assert!(errors[0]
            .message
            .ends_with("available connectrules: 'z' at 1:1, 'a' at 2:3"));
    }

    #[test]
    fn bridge_signatures_and_rule_selection_use_the_same_nature_pair() {
        let src = "discipline pin; potential Level; flow Current; enddiscipline
            discipline pad; domain continuous; flow Current; potential Level; enddiscipline
            discipline other; potential Voltage; flow Current; enddiscipline
            nature Level; access=Read; endnature
            connectmodule driver(input logic d, output pin a);
                parameter real vsup=2;
            endconnectmodule
            connectrules rules;
                connect different (logic, other);
                connect driver (logic, pad);
                connect generic (logic, electrical);
            endconnectrules
            module source(output logic d); endmodule
            module top; pin x; source u(x); endmodule";
        let out = compile_vams(src, &Default::default()).unwrap();
        assert!(out.diagnostics.is_empty());
        assert_eq!(out.inserted_connectmodules[0].connectmodule, "driver");

        let bad = src.replace("driver (logic, pad)", "driver (logic, other)");
        let errors = compile_vams(&bad, &Default::default()).unwrap_err();
        assert_eq!(errors.len(), 1);
        assert_eq!(errors[0].code, "VAMS-L002");
        assert!(errors[0]
            .message
            .contains("destination discipline mismatch"));
        assert_eq!(errors[0].span.start, bad.rfind("other").unwrap());
    }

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
    fn connectmodule_integer_defaults_require_exact_i32_values() {
        for (expr, token) in [("3.7", "3.7"), ("1e20", "1e20"), ("1/0", "/")] {
            let src = format!(
                "connectmodule c; parameter integer k={expr}; endconnectmodule
                               module top; endmodule"
            );
            let errors = compile_vams(&src, &Default::default()).unwrap_err();
            assert_eq!(errors[0].code, "VAMS-ELAB007");
            assert_eq!(&src[errors[0].span.start..errors[0].span.end], token);
        }
    }

    #[test]
    fn thresholds_must_be_within_declared_and_overridden_rails() {
        for supply in ["vsup", "vdd"] {
            let src = format!(
                "connectmodule c(input logic d, output electrical a);
                parameter real vss=1, {supply}=3, vtlo=1, vthi=3;
                endconnectmodule module top; endmodule"
            );
            compile_vams(&src, &Default::default()).unwrap();
            for bad in [
                src.replace("vtlo=1", "vtlo=0.9"),
                src.replace("vthi=3", "vthi=3.1"),
            ] {
                let errors = compile_vams(&bad, &Default::default()).unwrap_err();
                assert_eq!(errors[0].code, "VAMS-L004");
            }
        }
        for bad in [".vthi(3.1)", ".vtlo(-0.1)"] {
            let src = SOURCE
                .replace("vthi=0.7*vdd", "vtlo=0, vthi=0.7*vdd")
                .replace(".rout(20)", bad);
            let errors = compile_vams(&src, &Default::default()).unwrap_err();
            assert_eq!(errors[0].code, "VAMS-L004");
        }
    }

    #[test]
    fn invalid_override_identifies_the_selected_rule_and_preserves_the_net_and_model() {
        let src = "connectmodule drive(input logic d, output electrical a);
  parameter real vsup=1.8, rout=50;
endconnectmodule
connectrules z_first;
  connect drive #(.rout(0)) (logic,electrical);
endconnectrules
connectrules a_last; connect drive (logic,electrical); endconnectrules
module load(input electrical x); endmodule
module tap(input logic x); endmodule
module top(input logic din); load u(din); tap monitor(din); endmodule";
        let start = src.find("connect drive").unwrap();
        for errors in [
            compile_vams(src, &Default::default()).unwrap_err(),
            crate::compile_typed_vams_for_circuit(src, &Default::default()).unwrap_err(),
        ] {
            assert_eq!(errors.len(), 1, "{errors:?}");
            let error = &errors[0];
            assert_eq!(error.code, "VAMS-L004");
            assert_eq!(
                error.span,
                crate::Span::new(5, 3, start, start + "connect".len())
            );
            assert!(
                error
                    .message
                    .contains("top.din (drive) for logic -> electrical"),
                "{error}"
            );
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
