//! Check top-level four-state transport on the preprocessed design.
use super::{
    hierarchy::{definition, modules, Words},
    sky130, BTreeSet, Result,
};
use zams_cli::map_v4::REASON_BACKEND_LACKS_4STATE_POWER;

pub(in crate::cosim) struct PowerPorts {
    scalars: BTreeSet<String>,
}

impl PowerPorts {
    pub(super) fn inspect(words: Words<'_>, top: &str) -> Result<Self> {
        let decl = definition(&modules(words), top)?;
        let ports = sky130::port_types(decl, top)?;
        let scalars = ports
            .into_iter()
            .filter(|(_, port)| port.plain_four_state && port.bounds.is_none())
            .map(|(name, _)| name)
            .collect();
        Ok(Self { scalars })
    }

    pub(in crate::cosim) fn check(&self, name: &str) -> Result<()> {
        if !self.scalars.contains(name) {
            return Err(crate::outcome::input(format!(
                "{REASON_BACKEND_LACKS_4STATE_POWER}: {name} requires a four-state scalar top port"
            )));
        }
        Ok(())
    }
}
