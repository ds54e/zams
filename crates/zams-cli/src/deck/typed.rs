//! A typed law is lowered once per deck. Each circuit gets its own MNA rows.
use super::typed_diagnostic;
use crate::{devices::laplace::Transfer, Result};
use std::{path::Path, sync::Arc};
use zams_solve::{CircuitBuilder, Node, GROUND};
use zams_vams::{Diagnostic, Span, TypedAnalogIr};

pub(crate) struct TypedLaw {
    pub ir: Arc<TypedAnalogIr>,
    terminals: usize,
    filters: Vec<Transfer>,
}

impl TypedLaw {
    pub fn compile(source: &str, path: &Path, top_module: Option<String>) -> Result<Self> {
        let options = zams_vams::ElaborateOptions {
            top_module,
            ..Default::default()
        };
        let ir = zams_vams::compile_typed_vams_for_circuit(source, &options).map_err(|ds| {
            ds.into_iter()
                .map(|d| typed_diagnostic(path, d))
                .collect::<Vec<_>>()
                .join("\n")
        })?;
        Self::new(ir, path)
    }

    fn new(ir: TypedAnalogIr, path: &Path) -> Result<Self> {
        let terminals = ir.nodes().len();
        let filters = ir
            .laplace_sites()
            .iter()
            .map(|site| {
                Transfer::from_site(site).map_err(|e| {
                    typed_diagnostic(
                        path,
                        Diagnostic::error("VAMS-BIND001", site.span, e.to_string()),
                    )
                })
            })
            .collect::<std::result::Result<_, _>>()?;
        let (ir, _) = ir
            .bind_laplace_sites(vec![(); terminals], |_| Ok(()))
            .map_err(|d| typed_diagnostic(path, d))?;
        if ir.delay_taps().is_empty() {
            ir.validate_current_law()
                .map_err(|d| typed_diagnostic(path, d))?;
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
            .next()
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
            transfer.stamp(b, [GROUND, y], [a, GROUND]);
        }
    }
}
