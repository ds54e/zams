//! BSIM4 descriptors with D, G, S, B terminal order and SI geometry.
use super::*;

const NODES: [&str; 11] = [
    "d", "g", "s", "b", "di", "si", "gi", "gm", "bi", "sbulk", "dbulk",
];
const ARCHIVE_SHA256: &str = "e36c2a20488d8fe4a9111e04686d192ed603ecc5ee118709148718913e892f35";
const DI: usize = 4;
const SI: usize = 5;
const SB: usize = 9;
const DB: usize = 10;

pub(super) fn alias(name: &str) -> &str {
    match name.to_ascii_lowercase().as_str() {
        "m" => "$mfactor",
        "min" => "minsd",
        "delvt0" => "delvto",
        "vtho" => "vth0",
        "lvtho" => "lvth0",
        "wvtho" => "wvth0",
        "pvtho" => "pvth0",
        _ => name,
    }
}

pub(super) fn numeric(name: &str, value: f64, param: Parameter, va: bool) -> Result<f64> {
    // Berkeley declares NF as real but accepts only integral finger counts.
    if (param.flags & PARA_TY_MASK == PARA_TY_INT || name.eq_ignore_ascii_case("nf"))
        && value.fract() != 0.
    {
        return Err(invalid(format!("expected integer BSIM4 {name}")));
    }
    match alias(name).to_ascii_lowercase().as_str() {
        // SPICE BINUNIT=2 selects inverse metres, as does VA BINUNIT=0.
        "binunit" if va && value == 2. => Ok(0.),
        "type" if value.abs() != 1. => Err(invalid("BSIM4 type must be +1 or -1")),
        "w" | "l" | "nf" | "$mfactor" if value <= 0. => {
            Err(invalid(format!("nonpositive BSIM4 {name}")))
        }
        _ => Ok(value),
    }
}

pub(super) struct Junctions {
    c0: [f64; 2],
    slots: [[usize; 4]; 2],
}

impl Junctions {
    pub(super) fn stamp(&self, scatter: &ScatterMap, v: &[f64], jq: &mut [f64]) {
        let at = |i: usize| {
            v.get(scatter.node_mapping[i] as usize)
                .copied()
                .unwrap_or(0.)
        };
        // Keep the VA subtraction order for vbd_jct, including reverse mode.
        let zero = [at(SB) == at(SI), at(DB) - at(SI) == at(DI) - at(SI)];
        for ((active, c), slots) in zero.into_iter().zip(self.c0).zip(self.slots) {
            if active {
                for (k, delta) in slots.into_iter().zip([c, -c, -c, c]) {
                    jq[k] += delta;
                }
            }
        }
    }
}

impl OsdiArena {
    // The CLI compatibility build changes only the descriptor name. Its
    // explicit residual marker identifies the wrapper even if a required
    // correlation output is missing. Let get_opvar report that error.
    pub(super) fn is_berkeley_bsim4(&self) -> bool {
        let model = self.model();
        model.name.eq_ignore_ascii_case("bsim4_ecl")
            || (model.name.eq_ignore_ascii_case("bsim4va")
                && (self.lib.explicit_residuals || model.params.contains_key("corl_d")))
    }

    pub(super) fn drain_gate(&mut self) -> Result<Option<crate::DrainGate>> {
        if !self.is_berkeley_bsim4() || self.get_int_param(ParamScope::Model, "tnoimod")? != 2 {
            return Ok(None);
        }
        if self.node_names() != NODES {
            return Err(invalid("unexpected BSIM4 correlated noise node layout"));
        }
        let d = self.get_opvar("corl_d")?;
        let g = self.get_opvar("corl_g")?;
        let tau = self.get_opvar("corl_tau")?;
        let mode = self.get_opvar("corl_mode")?;
        if !mode.is_finite() || [d, g, tau].iter().any(|v| !v.is_finite() || *v < 0.) {
            return Err(invalid("invalid BSIM4 correlated noise"));
        }
        let (drain, source) = if mode >= 0. { (DI, SI) } else { (SI, DI) };
        Ok(Some(crate::DrainGate {
            drain: self.scatter.external_node(drain)?,
            source: self.scatter.external_node(source)?,
            gate: self.scatter.external_node(6)?,
            drain_amplitude: d.sqrt(),
            gate_amplitude: g.sqrt(),
            tau,
        }))
    }

    /// True if the only colored source is typed BSIM4 channel flicker.
    /// For SKY130 use the model built by `pdk/prepare_bsim4_ecl.py`.
    pub fn supports_bsim4_noise(&self) -> bool {
        self.bsim4_channel_indices().is_some()
    }

    // The empirical law is proportional to KF at every bias.
    // FNOIMOD=1 uses oxide trap densities even when KF is zero.
    pub(super) fn bsim4_flicker_disabled(&mut self) -> bool {
        (self.lib.sha256() == Some(ARCHIVE_SHA256) || self.is_berkeley_bsim4())
            && self.supports_bsim4_noise()
            && matches!(self.get_int_param(ParamScope::Model, "tnoimod"), Ok(0..=2))
            && matches!(self.get_int_param(ParamScope::Model, "fnoimod"), Ok(0))
            && matches!(self.get_real_param(ParamScope::Model, "kf"), Ok(0.))
    }

    fn bsim4_channel_indices(&self) -> Option<(usize, usize)> {
        use crate::noise::NoiseTransfer;
        let model = self.model();
        if !(model.name.eq_ignore_ascii_case("bsim4va") || self.is_berkeley_bsim4())
            || model.terminals != 4
            || self.node_names() != NODES
            || model.load_noise_params.is_none()
        {
            return None;
        }
        let mut thermal = None;
        let mut flicker = None;
        for entry in &model.noise {
            let pair = (entry.nodes.node_1 as usize, entry.nodes.node_2 as usize);
            match (&entry.transfer, entry.name.as_str(), pair) {
                (NoiseTransfer::Kcl, "thermal", (DI, SI)) if thermal.is_none() => {
                    thermal = Some(entry.index);
                }
                (NoiseTransfer::Flicker, "flicker", (DI, SI)) if flicker.is_none() => {
                    flicker = Some(entry.index);
                }
                (NoiseTransfer::Kcl, name, _) if name != "thermal" => (),
                _ => return None,
            }
        }
        Some((thermal?, flicker?))
    }

    pub(super) fn bsim4_channel_noise(
        &self,
        density: &[f64],
        exponents: &[f64],
    ) -> Result<Option<crate::Bsim4ChannelNoise>> {
        let Some((thermal, flicker)) = self.bsim4_channel_indices() else {
            return Ok(None);
        };
        let exponent = exponents[flicker];
        if !exponent.is_finite() || exponent < 0. {
            return Err(invalid("invalid BSIM4 flicker exponent"));
        }
        // load_noise at 1 Hz includes native multiplicity scaling.
        Ok(Some(crate::Bsim4ChannelNoise {
            drain: self.scatter.external_node(DI)?,
            source: self.scatter.external_node(SI)?,
            thermal: density[thermal],
            flicker: density[flicker],
            exponent,
        }))
    }

    // Separate circuit ties and ground so individual terminal residuals survive.
    // The snapshot includes the native node map, limiter state and last bias.
    fn probe_bsim4<T>(
        &mut self,
        collapse: bool,
        probe: impl FnOnce(&mut Self) -> Result<T>,
    ) -> Result<T> {
        let uncollapsed;
        let bits = if collapse {
            &self.scatter.collapse_bits
        } else {
            uncollapsed = vec![0; self.model().pairs.len()];
            &uncollapsed
        };
        let pins = ScatterMap::build(self.model(), &[0, 1, 2, 3], 4, bits)?;
        if pins.node_mapping.contains(&GROUND) {
            return Err(invalid("unexpected grounded BSIM4 internal node"));
        }
        let image = self.snapshot();
        let original = self.replace_scatter(Arc::new(pins));
        self.bind_nodes();
        let result = probe(self);
        self.replace_scatter(original);
        self.restore(&image)?;
        result
    }

    pub(super) fn prepare_bsim4(&mut self) -> Result<()> {
        // Only the archived binary drops the tangent of Qbs/Qbd at zero.
        // Do not double-stamp the junction adapter or a recompiled VA model.
        if self.lib.sha256() != Some(ARCHIVE_SHA256) || self.node_names() != NODES {
            return Ok(());
        }
        let mut slots = [[0; 4]; 2];
        for (indices, (a, b)) in slots.iter_mut().zip([(SB, SI), (DB, DI)]) {
            for (k, (r, c)) in indices.iter_mut().zip([(a, a), (a, b), (b, a), (b, b)]) {
                *k = self
                    .model()
                    .jac
                    .iter()
                    .position(|j| {
                        j.nodes.node_1 as usize == r
                            && j.nodes.node_2 as usize == c
                            && j.react_ptr_off != u32::MAX
                    })
                    .ok_or_else(|| invalid("missing BSIM4 junction entry"))?;
            }
        }
        // The forward depletion law is exactly Q(v) = C0*v + k*v².
        // Isolate its two bulk rows before any internal or terminal ties.
        let h = f64::from(self.get_int_param(ParamScope::Model, "type")?) * 1e-3;
        let c0 = self.probe_bsim4(false, |arena| {
            let mut sample = |bias| -> Result<[f64; 2]> {
                let mut v = [0.; NODES.len()];
                v[8..].fill(bias);
                let out = arena.eval_residuals_with_gmin(&v, 0., ANALYSIS_TRAN, arena.gmin)?;
                Ok([out.q[SB], out.q[DB]])
            };
            let a = sample(h)?;
            let b = sample(2. * h)?;
            Ok(std::array::from_fn(|i| (4. * a[i] - b[i]) / (2. * h)))
        })?;
        if !c0.iter().all(|v| v.is_finite()) {
            return Err(invalid("nonfinite BSIM4 junction capacitance"));
        }
        self.junctions = Some(Box::new(Junctions { c0, slots }));
        Ok(())
    }

    pub(super) fn bsim4_without_outputs(&self) -> bool {
        self.model().name.eq_ignore_ascii_case("bsim4va")
            && self.model().terminals == 4
            && self.node_names() == NODES
            && !self
                .model()
                .params
                .values()
                .any(|p| p.flags & PARA_KIND_MASK == PARA_KIND_OPVAR)
    }
}

impl OsdiArena {
    // BSIM4 VA has no named outputs. Use signed currents into the terminals
    // and the low-frequency admittance G + s*C. Vth, Vdsat and region are
    // internal quantities unavailable through this descriptor.
    pub(super) fn bsim4_opvars<const N: usize>(
        &mut self,
        bias: &[f64],
        time: f64,
        names: [&str; N],
    ) -> Result<[Option<f64>; N]> {
        if bias.len() != self.active_nodes() || !bias.iter().all(|v| v.is_finite()) {
            return Err(invalid("invalid BSIM4 operating point bias"));
        }
        let volts = self
            .scatter
            .node_mapping
            .iter()
            .map(|&s| bias.get(s as usize).copied().unwrap_or(0.))
            .collect::<Vec<_>>();
        self.probe_bsim4(true, |a| {
            let mut v = vec![0.; a.active_nodes()];
            for (&slot, &value) in a.scatter.node_mapping.iter().zip(&volts) {
                v[slot as usize] = value;
            }
            let dc = a.eval(&v, time, ANALYSIS_DC | ANALYSIS_STATIC)?;
            let [id, ig, is, ib] = std::array::from_fn(|i| dc.f[i]);
            let ac = a.eval(&v, time, ANALYSIS_AC)?;
            let mut y = [[[0.; 2]; NODES.len()]; NODES.len()];
            for (k, &(r, c)) in ac.scatter.jacobian.iter().enumerate() {
                let entry = &mut y[r as usize][c as usize];
                entry[0] += ac.jr[k];
                entry[1] += ac.jq[k];
            }
            // Eliminate uncollapsed access resistances in G+s*C, retaining
            // first order in s. A raw external diagonal would include Rseries.
            for k in (4..v.len()).rev() {
                let [g, c] = y[k][k];
                if g == 0. || !g.is_finite() {
                    return Err(invalid("singular BSIM4 internal conductance"));
                }
                for r in 0..k {
                    let alpha = y[r][k][0] / g;
                    let beta = (y[r][k][1] - alpha * c) / g;
                    for j in 0..k {
                        y[r][j][0] -= alpha * y[k][j][0];
                        y[r][j][1] -= alpha * y[k][j][1] + beta * y[k][j][0];
                    }
                }
            }
            // Each compact charge row belongs to one physical electrode.
            let mut q = [0.; 4];
            for (node, terminal) in [0, 1, 2, 3, 0, 2, 1, 1, 3, 3, 3].into_iter().enumerate() {
                let row = ac.scatter.node_mapping[node];
                if !ac.scatter.node_mapping[..node].contains(&row) {
                    q[terminal] += ac.q[row as usize];
                }
            }
            let result = names.map(|name| {
                Some(match name.to_ascii_lowercase().as_str() {
                    "id" | "ids" | "cd" => id,
                    "ig" => ig,
                    "ib" => ib,
                    "is" => is,
                    "vgs" => v[1] - v[2],
                    "vds" => v[0] - v[2],
                    "vbs" => v[3] - v[2],
                    "vbd" => v[3] - v[0],
                    "gm" => y[0][1][0],
                    "gds" => y[0][0][0],
                    "gmb" | "gmbs" => y[0][3][0],
                    "cgg" | "cggb" => y[1][1][1],
                    "cgd" | "cgdb" => y[1][0][1],
                    "cgs" | "cgsb" => y[1][2][1],
                    "cgb" => y[1][3][1],
                    "qd" => q[0],
                    "qg" => q[1],
                    "qs" => q[2],
                    "qb" => q[3],
                    _ => return None,
                })
            });
            if !result.iter().flatten().all(|v| v.is_finite()) {
                return Err(invalid("nonfinite BSIM4 operating point"));
            }
            Ok(result)
        })
    }
}
