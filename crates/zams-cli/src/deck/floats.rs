//! Choose the reference law after the analysis and its *explicit* outputs
//! are known. Wildcard RAW expansion and default display columns are observers.
use super::LoadedDeck;
use crate::{cards::Analysis, measure, outcome, wave::raw, Result};
use std::collections::BTreeMap;
use zams_solve::{Circuit, FloatPolicy};

impl LoadedDeck {
    pub(crate) fn plan_floats<'a>(
        &self,
        c: &mut Circuit,
        kind: Analysis,
        flags: &BTreeMap<String, String>,
        writes: impl Iterator<Item = &'a raw::Request>,
    ) -> Result<()> {
        self.bind_float_policy(c, kind, flags, writes)?;
        if let Some(note) = c.charge_closure_note() {
            eprintln!("{note}");
        }
        Ok(())
    }

    pub(crate) fn bind_float_policy<'a>(
        &self,
        c: &mut Circuit,
        kind: Analysis,
        flags: &BTreeMap<String, String>,
        writes: impl Iterator<Item = &'a raw::Request>,
    ) -> Result<()> {
        use Analysis::*;
        use FloatPolicy::*;
        let policy = if flags.contains_key("--strict-dc-float") {
            StrictConductive
        } else {
            match kind {
                Tran if !self.uic => PassiveChargeClosure,
                Ac => FloatPolicy::ac(&crate::analysis::prepare_sweep(self, "ac", flags)?),
                Tran | Op | Dc | Noise | Sp | Tf | Sens | Four | Stb | Xf | Hb | Pss | Pnoise
                | Hbxf => StrictConductive,
            }
        };
        let mut probes = Vec::new();
        if policy == PassiveChargeClosure {
            let cli = flags
                .get("--probe")
                .into_iter()
                .flat_map(|s| super::probe::list(s));
            for label in self
                .saves
                .labels
                .iter()
                .map(String::as_str)
                .chain(cli)
                .chain(writes.flat_map(|r| r.vectors.iter().map(String::as_str)))
            {
                // Bias-only device outputs are bound separately by the waveform
                // writer. Collect their physical pins as well as branch rows.
                if let Ok(raw::BoundSignal(p, n, _)) = raw::bind_static(self, c, label) {
                    probes.extend([p, n]);
                }
                if let Ok(raw::Observable::Device { device, .. } | raw::Observable::Branch(device)) =
                    raw::Observable::parse(label)
                {
                    if let Ok(name) = self.element_name(&device) {
                        if let Some(e) = self.elements().iter().find(|e| e.name == name) {
                            probes.extend(e.nodes.iter().filter_map(|s| c.probe_node(s)));
                        }
                    }
                }
            }
            for m in measure::start_deck(self, kind.measurement_analysis(), c)? {
                probes.extend(m.probe_pairs().flatten());
            }
            if kind == Tran {
                for request in &self.four {
                    let (_, (p, n)) = request.resolve(self, c)?;
                    probes.extend([p, n]);
                }
            }
        }
        c.plan_floats(policy, &probes).map_err(outcome::execution)
    }
}
