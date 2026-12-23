//! Source-free reference executable for exercising the shared CLI and pipe.
//! HDL executables supply their own loader to the same run_stdio entry point.
use std::process::ExitCode;
use zams_cosim_runner_core::{run_stdio, DigitalBackend, Edges, Logic, Port, Result};

struct Dff {
    ports: [Port; 4],
    q: u64,
}

impl DigitalBackend for Dff {
    fn design_id(&self) -> &str {
        "builtin-dff-v1"
    }

    fn ports(&self) -> &[Port] {
        &self.ports
    }

    fn settle(&mut self, _: &[u64]) -> Result<()> {
        Ok(())
    }

    fn commit(&mut self, edges: &Edges<'_>) -> Result<()> {
        if edges.rising(0) || edges.async_reset(1, false) {
            self.q = if edges.current[1] == 0 {
                0
            } else {
                edges.current[2]
            };
        }
        Ok(())
    }

    fn output(&self, _: usize) -> Result<Logic> {
        Ok(Logic::Value(self.q))
    }
}

impl zams_cosim_runner_core::TypedBackend for Dff {
    fn settle_typed(
        &mut self,
        _: &[zams_cosim_runner_core::LogicVector],
        _: Option<&[zams_cosim_runner_core::LogicVector]>,
    ) -> Result<()> {
        Ok(())
    }
    fn output_typed(&self, _: usize) -> Result<zams_cosim_runner_core::LogicVector> {
        zams_cosim_runner_core::LogicVector::new(8, vec![self.q], vec![0])
    }
}
fn main() -> ExitCode {
    let result = run_stdio(|design| {
        if design.top != "Dff" || !design.sources.is_empty() {
            return Err("the reference runner accepts --top Dff without source files".into());
        }
        Ok(Dff {
            ports: [
                Port::input("clk", 1),
                Port::input("rst_n", 1),
                Port::input("d", 8),
                Port::output("q", 8),
            ],
            q: 0,
        })
    });
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("zams-cosim-runner-core: {e}");
            ExitCode::FAILURE
        }
    }
}
