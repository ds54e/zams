use super::super::{CenterSurface, Failure};
use crate::{
    cosim_config::reader::Json,
    pdk_install::{hex, sha256_bytes},
    quote_json,
};

#[derive(Clone, Copy, Debug, Default)]
pub struct Budget {
    pub max_steps: u64,
    pub max_evals: u64,
    pub steps_used: u64,
    pub evals_used: u64,
}

#[derive(Clone, Debug)]
pub struct CenterFreeze {
    pub deck_sha256: String,
    pub spec_sha256: String,
    pub osdi_manifest_sha256: String,
    pub pdk_bundle_sha256: String,
    pub seed: u64,
    pub budget: Budget,
    pub radius: f64,
    pub radius_min: f64,
    pub design_axes: Vec<String>,
    pub initial: Vec<f64>,
    pub grid_step: Vec<f64>,
    pub bounds: Vec<(f64, f64)>,
}

impl CenterFreeze {
    /// Length-prefixed UTF-8 and little-endian 64-bit words. Usage counters are runtime state.
    pub fn sha256(&self) -> String {
        let mut bytes = b"zams.center/1".to_vec();
        for s in [
            &self.deck_sha256,
            &self.spec_sha256,
            &self.osdi_manifest_sha256,
            &self.pdk_bundle_sha256,
        ]
        .into_iter()
        .chain(&self.design_axes)
        {
            bytes.extend((s.len() as u64).to_le_bytes());
            bytes.extend(s.as_bytes());
        }
        for n in [
            self.seed,
            self.budget.max_steps,
            self.budget.max_evals,
            self.radius.to_bits(),
            self.radius_min.to_bits(),
        ] {
            bytes.extend(n.to_le_bytes());
        }
        for x in self
            .initial
            .iter()
            .chain(&self.grid_step)
            .copied()
            .chain(self.bounds.iter().flat_map(|&(a, b)| [a, b]))
        {
            bytes.extend(x.to_le_bytes());
        }
        hex(&sha256_bytes(&bytes))
    }
}

#[derive(Clone, Debug, Default)]
pub struct CenterProgress {
    pub step: u64,
    pub radius: f64,
    pub worst_beta: f64,
    pub current_design: Vec<f64>,
    pub evals_used: u64,
    pub freeze_sha256: String,
    pub initial_beta: f64,
    pub surfaces: Vec<CenterSurface>,
}

impl CenterProgress {
    pub fn verify(&self, f: &CenterFreeze) -> Result<(), Failure> {
        if self.freeze_sha256 != f.sha256() {
            return Err(Failure::Freeze);
        }
        Ok(())
    }
    pub fn json(&self) -> String {
        let surfaces = self
            .surfaces
            .iter()
            .map(CenterSurface::json)
            .collect::<Vec<_>>()
            .join(",");
        format!(
            concat!(
                r#"{{"step":{},"radius":{:?},"worst_beta":{:?},"current_design":{:?},"#,
                r#""evals_used":{},"freeze_sha256":{},"initial_beta":{:?},"surfaces":[{}]}}"#
            ),
            self.step,
            self.radius,
            self.worst_beta,
            self.current_design,
            self.evals_used,
            quote_json(&self.freeze_sha256),
            self.initial_beta,
            surfaces
        )
    }

    pub fn parse(src: &str) -> Result<Self, Failure> {
        let mut j = Json::new(src, "center");
        let mut p = Self::default();
        let mut fields = 0;
        j.object(|key, j| {
            fields += 1;
            match key {
                "step" => p.step = j.number()?.parse()?,
                "radius" => p.radius = j.finite()?,
                "worst_beta" => p.worst_beta = j.finite()?,
                "current_design" => p.current_design = j.array(|j| j.finite())?,
                "evals_used" => p.evals_used = j.number()?.parse()?,
                "freeze_sha256" => p.freeze_sha256 = j.string()?,
                "initial_beta" => p.initial_beta = j.finite()?,
                "surfaces" => p.surfaces = j.array(CenterSurface::parse)?,
                _ => return Err("unknown center field".into()),
            }
            Ok(())
        })
        .map_err(|_| Failure::Freeze)?;
        if fields != 8 || !j.rest().trim().is_empty() {
            return Err(Failure::Freeze);
        }
        Ok(p)
    }
}
