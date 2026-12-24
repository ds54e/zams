//! VAMS sources are relative to the connect map and owned by explicit islands.
use super::{check_island, identifier, Json, Map};
use crate::{compile::digest, deck::TypedLaw, Result};
use std::{
    fmt::Write,
    path::{Path, PathBuf},
    sync::Arc,
};
use zams_cli::vams::DriverEvents;
use zams_solve::CircuitBuilder;

pub(super) struct Declaration {
    island: String,
    path: String,
    module: String,
    typed: bool,
}

impl Declaration {
    pub(super) fn parse(j: &mut Json<'_>) -> Result<Self> {
        let (mut island, mut typed, mut driver, mut top, mut module) = Default::default();
        j.object(|key, j| {
            let field = match key {
                "island" => &mut island,
                "typed" => &mut typed,
                "driver" => &mut driver,
                "top" => &mut top,
                "module" => &mut module,
                _ => return Err(format!("unknown vams field {key:?}").into()),
            };
            *field = Some(j.string()?);
            Ok(())
        })?;
        let (path, module, typed) = match (typed, top, driver, module) {
            (Some(path), Some(top), None, None) => (path, top, true),
            (None, None, Some(path), Some(module)) => (path, module, false),
            _ => return Err("vams entry requires typed and top, or driver and module".into()),
        };
        identifier(&module)?;
        if path.is_empty() {
            return Err("empty vams source path".into());
        }
        Ok(Self {
            island: island.ok_or("vams entry requires island")?,
            path,
            module,
            typed,
        })
    }

    pub(super) fn load(self, map: &Map, dir: &Path) -> Result<Binding> {
        check_island(&map.islands, Some(&self.island))?;
        let path = dir.join(self.path);
        let source = crate::source_text::read_bounded_regular_string(
            &path,
            crate::source_text::MAX_CONFIG_BYTES,
        )
        .map_err(|e| format!("{}: {e}", path.display()))?;
        let hash = digest(source.as_bytes())?;
        let model = if self.typed {
            Model::Typed(Arc::new(TypedLaw::compile(
                &source,
                &path,
                Some(self.module.clone()),
                "cosim",
            )?))
        } else {
            let ast = zams_vams::parse_vams(&source)
                .map_err(|ds| crate::deck::vams_diagnostics(&path, ds))?;
            Model::Driver(ast)
        };
        Ok(Binding {
            island: self.island,
            module: self.module,
            path,
            hash,
            model,
        })
    }
}

enum Model {
    Typed(Arc<TypedLaw>),
    Driver(zams_vams::SourceFile),
}

pub(super) struct Binding {
    island: String,
    module: String,
    path: PathBuf,
    hash: String,
    model: Model,
}

impl Map {
    pub(in crate::cosim) fn attach_laws(&self, name: &str, deck: &mut crate::deck::LoadedDeck) {
        for b in self.vams.iter().filter(|b| b.island == name) {
            if let Model::Typed(law) = &b.model {
                deck.typed.push((law.clone(), b.path.clone()));
            }
        }
    }

    pub(crate) fn bind_drivers(
        &self,
        name: &str,
        builder: &mut CircuitBuilder,
        part: u32,
    ) -> Result<DriverEvents> {
        let mut events = DriverEvents::default();
        for b in self.vams.iter().filter(|b| b.island == name) {
            if let Model::Driver(ast) = &b.model {
                zams_cli::vams::bind_parsed_driver(
                    builder,
                    ast,
                    &b.path,
                    &b.module,
                    part,
                    &mut events,
                )
                .map_err(|e| format!("island {name:?}, {}: {e}", b.path.display()))?;
            }
        }
        Ok(events)
    }

    pub(in crate::cosim) fn check_save(&self) -> Result<()> {
        for b in &self.vams {
            if let Model::Typed(law) = &b.model {
                if !zams_cli::vams::TypedDevice::supports_checkpoint(&law.ir) {
                    return Err(format!("--save-at requires typed device checkpoint support in island {:?}, module {:?} ({})", b.island, b.module, b.path.display()).into());
                }
            }
        }
        Ok(())
    }

    pub(super) fn include_vams_identity(&mut self) -> Result<()> {
        let key = &mut self.source;
        if self.vams.is_empty() {
            return Ok(());
        }
        // Names are simple identifiers and hashes have fixed width. Keep declaration order.
        key.push_str("\nvams-1\n");
        for b in &self.vams {
            let kind = match b.model {
                Model::Typed(_) => "typed",
                Model::Driver(_) => "driver",
            };
            writeln!(key, "{} {kind} {} {}", b.island, b.hash, b.module)?;
        }
        Ok(())
    }
}
