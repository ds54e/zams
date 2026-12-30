//! External runner handoff. Only the module boundary is elaborated here.
//! RTL bodies remain in the original Veryl sources for the runner.
use super::*;
use crate::PortDir;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct VerylPort {
    pub name: String,
    pub direction: PortDir,
    /// Preserve clock/reset polarity and the bit/logic distinction.
    pub ty: String,
    pub width: u32,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct VerylModule {
    pub name: String,
    pub source: PathBuf,
    pub line: usize,
    pub ports: Vec<VerylPort>,
}

/// One selected adapter. Metadata-only projects have no native top.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct VerylRunnerContract {
    pub inputs: Arc<VerylCompilationPlan>,
    pub top: Option<Arc<VerylModule>>,
}

impl VerylCompilationPlan {
    /// Look up a top by its case-insensitive netlist name.
    pub fn module(&self, name: &str) -> Option<&Arc<VerylModule>> {
        self.modules.get(&name.to_ascii_lowercase())
    }

    /// Preserve metadata-only projects for pre-existing netlist adapters.
    pub fn elaborate(
        self: &Arc<Self>,
        master: &str,
        pins: &[String],
    ) -> Result<VerylRunnerContract, String> {
        if self.sources.is_empty() {
            return Ok(VerylRunnerContract {
                inputs: self.clone(),
                top: None,
            });
        }
        self.elaborate_native(master, pins)
    }

    /// Explicit projects require a native top. Netlist names are ASCII case
    /// folded. Preserve source spelling and bind one formal per port or bus.
    pub fn elaborate_native(
        self: &Arc<Self>,
        master: &str,
        pins: &[String],
    ) -> Result<VerylRunnerContract, String> {
        let manifest = self.project.manifest_path.display();
        let module = self.module(master).ok_or_else(|| {
            let available = self
                .modules
                .values()
                .map(|m| m.name.as_str())
                .collect::<Vec<_>>();
            format!("{manifest}: missing Veryl module {master}, available modules: {available:?}")
        })?;
        if module.ports.len() != pins.len()
            || !module
                .ports
                .iter()
                .zip(pins)
                .all(|(port, pin)| port.name.eq_ignore_ascii_case(pin))
        {
            let names: Vec<_> = module.ports.iter().map(|p| &p.name).collect();
            return Err(format!(
                "{manifest}: {}:{}: Veryl module {} pin mismatch: expected {pins:?}, got {names:?}",
                module.source.display(),
                module.line,
                module.name
            ));
        }
        Ok(VerylRunnerContract {
            inputs: self.clone(),
            top: Some(module.clone()),
        })
    }
}

#[path = "scanner.rs"]
mod scanner;
use scanner::{identifier, Scanner};

impl Scanner<'_> {
    fn module(
        &mut self,
        path: &Path,
        modules: &mut BTreeMap<String, Arc<VerylModule>>,
    ) -> Result<(), String> {
        let line = self.line;
        let name = self.next()?;
        identifier(name)?;
        // Report both declaration sites before consuming the second body.
        let key = name.to_ascii_lowercase();
        if let Some(first) = modules.get(&key) {
            return Err(format!(
                "duplicate module {name} (first at {}:{})",
                first.source.display(),
                first.line
            ));
        }
        let ports = self.header(name, false)?;
        self.body()?;
        modules.insert(
            key,
            Arc::new(VerylModule {
                name: name.into(),
                source: path.into(),
                line,
                ports,
            }),
        );
        Ok(())
    }
}

pub(super) fn index_modules(
    path: &Path,
    src: &str,
    modules: &mut BTreeMap<String, Arc<VerylModule>>,
) -> Result<(), String> {
    let mut scanner = Scanner { rest: src, line: 1 };
    let mut scan = || loop {
        match scanner.next()? {
            "" => return Ok(()),
            "{" => scanner.body()?,
            "module" => scanner.module(path, modules)?,
            _ => {}
        }
    };
    scan().map_err(|e: String| format!("{}:{}: {e}", path.display(), scanner.line))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sv_free_elaboration() -> Result<(), Box<dyn std::error::Error>> {
        let root = std::env::temp_dir().join(format!("zams-veryl-contract-{}", std::process::id()));
        fs::create_dir(&root)?;
        let root = zams_api::clean_canonicalize(&root)?;
        fs::write(
            root.join("Veryl.toml"),
            "[project]\nname='demo'\nversion='0.6.1'",
        )?;
        let file = root.join("controller.veryl");
        let project = VerylProject::discover(&root)?.unwrap();
        let metadata = Arc::new(project.clone().compilation_plan()?);
        assert!(metadata.elaborate("controller", &[])?.top.is_none());

        fs::write(&file, "// module Controller {}")?;
        let missing = Arc::new(project.clone().compilation_plan()?);
        assert!(missing
            .elaborate("controller", &[])
            .unwrap_err()
            .contains("missing Veryl module controller"));

        fs::write(
            &file,
            r#"// module Fake {}
/* module Fake {} */
pub module Controller (
    clk: input clock,
    rst: input reset_async_low,
    data: input logic< 12 >,
    pad: inout tri logic,
    Q: output bit<12>,
) {
    always_ff {
        if_reset { Q = '0; }
        else { Q = data; }
    }
    // } module Fake {
}
module Helper {}
"#,
        )?;
        let plan = Arc::new(project.clone().compilation_plan()?);
        assert_eq!(plan.sources.as_slice(), std::slice::from_ref(&file));
        assert_eq!(plan.modules.len(), 2);
        let mut pins = ["clk", "rst", "data", "pad", "q"].map(String::from);
        let contract = plan.elaborate("controller", &pins)?;
        let top = contract.top.unwrap();
        assert_eq!((&top.source, top.line), (&file, 3));
        assert_eq!(top.name, "Controller");
        use PortDir::*;
        let ports: Vec<_> = top
            .ports
            .iter()
            .map(|p| (p.name.as_str(), p.direction, p.ty.as_str(), p.width))
            .collect();
        assert_eq!(
            ports,
            [
                ("clk", Input, "clock", 1),
                ("rst", Input, "reset_async_low", 1),
                ("data", Input, "logic", 12),
                ("pad", Inout, "tri logic", 1),
                ("Q", Output, "bit", 12),
            ]
        );
        assert!(plan
            .elaborate("fake", &[])
            .unwrap_err()
            .contains("missing Veryl module"));
        assert!(plan
            .elaborate("controller", &pins[..4])
            .unwrap_err()
            .contains("pin mismatch"));
        pins.swap(0, 1);
        assert!(plan
            .elaborate("controller", &pins)
            .unwrap_err()
            .contains("pin mismatch"));
        fs::write(root.join("other.veryl"), "module HELPER {}")?;
        let err = project.compilation_plan().unwrap_err();
        for msg in ["duplicate module", "controller.veryl", "other.veryl"] {
            assert!(err.contains(msg), "{err}");
        }
        fs::remove_dir_all(root)?;
        Ok(())
    }

    #[test]
    fn malformed_or_unsupported_boundaries_are_located() {
        for (src, expected) in [
            (
                "module M(a: input bit, A: output logic) {}",
                "duplicate port",
            ),
            ("module M(a: ref bit) {}", "direction"),
            ("module M(a: output custom) {}", "type"),
            ("module M(a: input bit<0>) {}", "width"),
            ("module M(a: input logic<W>) {}", "width"),
            ("module M(a input bit) {}", "expected"),
            ("module M(a: input bit {}", "expected"),
            ("module M() {", "unterminated body"),
            ("module M() { /* }", "unterminated comment"),
        ] {
            let err = index_modules(
                Path::new("bad.veryl"),
                &format!("\n{src}"),
                &mut BTreeMap::new(),
            )
            .unwrap_err();
            assert!(
                err.contains("bad.veryl:2") && err.contains(expected),
                "{err}"
            );
        }
    }
}
