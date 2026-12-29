//! A typed law is lowered once per deck. Each circuit gets its own MNA rows.
use crate::{devices::laplace::Transfer, Result};
use std::{path::Path, sync::Arc};
use zams_solve::{CircuitBuilder, Node, GROUND};
use zams_vams::{
    typed::{Capabilities, Trigger},
    Diagnostic, Span, TypedAnalogIr,
};

pub(crate) struct TypedLaw {
    pub ir: Arc<TypedAnalogIr>,
    terminals: usize,
    filters: Vec<Transfer>,
}

impl TypedLaw {
    pub fn compile(
        source: &str,
        path: &Path,
        top_module: Option<String>,
        analysis: &str,
    ) -> Result<Self> {
        let options = zams_vams::ElaborateOptions {
            top_module,
            ..Default::default()
        };
        let refusal = |span: Span, construct: &str, cause: &str| {
            let file = path.display();
            let Span { line, col, .. } = span;
            format!("UNSUPPORTED_VAMS {file}:{line}:{col} construct={construct} analysis={analysis} cause={cause}")
        };
        let diagnostics = |ds: Vec<Diagnostic>| {
            let mut message = String::new();
            for d in &ds {
                // Event diagnostics can point at an operator, a variable or
                // the @ itself. Classify by cause, independent of the spelling.
                if matches!(
                    d.code,
                    "VAMS-L006"
                        | "VAMS-TYPE001"
                        | "VAMS-TYPE004"
                        | "VAMS-TRANS001"
                        | "VAMS-BIND001"
                        | "VAMS-ELAB007"
                        | "TABLE_MODEL_UNSUPPORTED"
                ) {
                    let token = source.get(d.span.start..d.span.end).unwrap_or_default();
                    message.push_str(&refusal(d.span, token, d.code));
                    message.push('\n');
                }
            }
            message + &super::vams_diagnostics(path, ds)
        };
        let ir =
            zams_vams::compile_typed_vams_for_circuit(source, &options).map_err(diagnostics)?;
        let features = ir.capabilities().bits() & (Capabilities::EVENTS | Capabilities::TRANSITION);
        if features != 0 && !matches!(analysis, "tran" | "cosim") {
            for event in ir.events() {
                let construct = match event.trigger {
                    Trigger::Initial if ir.samples_initial_voltage() => "initial_step",
                    Trigger::Crossing { above: true, .. } => "above",
                    _ => continue,
                };
                return Err(refusal(event.span, construct, "VAMS-TYPE001").into());
            }
        }
        // Expression crossings can type-check and still require a guard
        // the circuit adapter cannot bind. Keep the source span until here.
        Self::bind(ir).map_err(|d| diagnostics(vec![d]).into())
    }

    fn bind(mut ir: TypedAnalogIr) -> std::result::Result<Self, Diagnostic> {
        ir.fold_laplace_gains();
        let terminals = ir.nodes().len();
        let filters = ir
            .laplace_sites()
            .iter()
            .map(|site| {
                Transfer::from_site(site)
                    .map_err(|e| Diagnostic::error("VAMS-BIND001", site.span, e.to_string()))
            })
            .collect::<std::result::Result<_, _>>()?;
        let (ir, _) = ir.bind_laplace_sites(vec![(); terminals], |_| Ok(()))?;
        // Full validation checks expression guards first. Defer the remaining
        // checks for delay taps only when the adapter can bind every guard.
        if ir.delay_taps().is_empty() || ir.expr_crossings().next().is_some() {
            ir.validate_current_law()?;
        } else {
            ir.validate_current_contributions()?;
        }
        Ok(Self {
            ir: Arc::new(ir),
            terminals,
            filters,
        })
    }

    pub fn dc_feedback_site(&self) -> Option<(Span, &'static str)> {
        self.ir
            .integrator_sites()
            .zip(self.ir.integrator_ics())
            .find_map(|(span, ic)| ic.is_none().then_some(span))
            .map(|s| (s, "idt"))
            .or_else(|| {
                self.ir
                    .laplace_sites()
                    .iter()
                    .find(|s| s.denominator[0] == 0.)
                    .map(|s| (s.span, "Laplace origin pole"))
            })
    }

    pub fn terminals(&self) -> &[String] {
        &self.ir.nodes()[..self.terminals]
    }

    pub fn stamp_filters(&self, b: &mut CircuitBuilder, nodes: &mut Vec<Node>) {
        // The IR appends (launch, output) pairs followed by KVL branch currents.
        // Only the original electrical terminals participate in electrical gmin.
        nodes.extend((self.terminals..self.ir.nodes().len()).map(|_| b.aux_unknown()));
        let (pairs, _) = nodes[self.terminals..].as_chunks::<2>();
        for (transfer, &[a, y]) in self.filters.iter().zip(pairs) {
            // The local law supplies -input on a. Complete a=input and y=H(s)*a.
            b.vccs(a, GROUND, a, GROUND, 1.);
            b.vccs(y, GROUND, y, GROUND, 1.);
            transfer.stamp_typed(b, a, y);
        }
    }
}
