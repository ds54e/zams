//! Operating point outputs reconstructed from OSDI residuals and Jacobians.
use super::*;

pub(crate) const VBIC: &[&str] = &[
    "gm", "go", "gmu", "gpi", "gx", "vbe", "vbc", "ib", "ic", "cbe", "cbc", "cbep", "cbcp", "ie",
    "is", "vce", "beta", "cje", "cjc", "ft",
];

pub(crate) fn vbic_layout(name: &str, nodes: &[String]) -> bool {
    // Both IHP builds use the same equations and node order. Only the
    // visibility of dt as a native terminal differs.
    crate::vbic_module(name).is_some()
        && nodes
            == [
                "c", "b", "e", "s", "dt", "cx", "ci", "bx", "bi", "ei", "bp", "si", "xf1", "xf2",
            ]
}

impl OsdiArena {
    // Undo external ties and ground on a frozen copy of the bias. Otherwise
    // KCL has already added e.g. emitter and substrate into the same row.
    fn separate_pins<T>(
        &mut self,
        bias: &[f64],
        probe: impl FnOnce(&mut Self, &[f64]) -> Result<T>,
    ) -> Result<T> {
        if bias.len() != self.active_nodes() {
            return Err(invalid("invalid operating point dimension"));
        }
        // Preserve private trailing ports. HiSIM_HV can short an omitted
        // substrate to temperature, which cannot become two external nets.
        let connected = self.scatter.terminals.len().min(self.model().terminals);
        let mut terminals: Vec<_> = (0..connected as u32).collect();
        if let Ok(roles) = self.lib.mos_roles(&self.model().name)
            && let Some(t) = roles.thermal
            && t < connected
            && self.scatter.node_mapping[t] == GROUND
        {
            terminals[t] = GROUND;
        }
        let pins = ScatterMap::build(
            self.model(),
            &terminals,
            terminals.len() as u32,
            &self.scatter.collapse_bits,
        )?;
        let mut v = vec![0.; pins.local_to_external.len()];
        for (&src, &dst) in self.scatter.node_mapping.iter().zip(&pins.node_mapping) {
            if dst != GROUND {
                v[dst as usize] = bias.get(src as usize).copied().unwrap_or(0.);
            }
        }
        let image = self.snapshot();
        let original = self.replace_scatter(Arc::new(pins));
        self.bind_nodes();
        let result = probe(self, &v);
        self.replace_scatter(original);
        // Stateless snapshots omit the native mapping. Restore it explicitly
        // before any further evaluation, including reads of ng_* opvars.
        self.bind_nodes();
        self.restore(&image)?;
        result
    }

    /// Physical F and Q in descriptor terminal order, before circuit ties.
    /// Use the same transient callbacks and internal collapse as the DAE.
    pub fn terminal_residuals(
        &mut self,
        bias: &[f64],
        time: f64,
        rates: Option<&[f64]>,
    ) -> Result<Vec<[f64; 3]>> {
        let slopes = rates
            .map(|dx| {
                let map = &self.scatter;
                map.node_mapping
                    .iter()
                    .map(|&i| {
                        if i == GROUND {
                            Ok(0.)
                        } else {
                            dx.get(map.local_to_external[i as usize] as usize)
                                .copied()
                                .ok_or_else(|| invalid("missing OSDI pin rate"))
                        }
                    })
                    .collect::<Result<Vec<_>>>()
            })
            .transpose()?;
        self.separate_pins(bias, |a, v| {
            let count = a.scatter.terminals.len().min(a.model().terminals);
            let mut dq = Vec::new();
            let stamp = if let Some(slopes) = slopes {
                let mut local = vec![0.; v.len()];
                for (&dst, rate) in a.scatter.node_mapping.iter().zip(slopes) {
                    if dst != GROUND {
                        local[dst as usize] = rate;
                    }
                }
                let stamp = a.eval(v, time, ANALYSIS_TRAN)?;
                dq.resize(v.len(), 0.);
                for (&(r, c), &cap) in stamp.scatter.jacobian.iter().zip(stamp.jq) {
                    if r != GROUND && c != GROUND {
                        dq[r as usize] += cap * local[c as usize];
                    }
                }
                stamp
            } else {
                a.eval_residuals_with_gmin(v, time, ANALYSIS_TRAN, a.gmin)?
            };
            Ok(stamp.scatter.node_mapping[..count]
                .iter()
                .map(|&row| {
                    let i = row as usize;
                    if row == GROUND {
                        [0.; 3]
                    } else {
                        [stamp.f[i], stamp.q[i], dq.get(i).copied().unwrap_or(0.)]
                    }
                })
                .collect())
        })
    }

    // PSP reports active-channel order and already includes its own MULT.
    // Convert its normalized currents to physical polarity at every pin.
    pub(super) fn psp_pin_current(&mut self, pin: &str) -> Result<f64> {
        let native = match pin {
            "ig" => "ige",
            "ib" => "ibe",
            "id" | "is" => {
                let sdint = self.get_opvar("sdint")?;
                if !sdint.is_finite() {
                    return Err(invalid("non-finite opvar sdint"));
                }
                match (pin, sdint < 0.) {
                    ("id", false) | ("is", true) => "ide",
                    _ => "ise",
                }
            }
            _ => return Err(OsdiError::UnknownParam(pin.into())),
        };
        let copies = self.get_real_param(ParamScope::Instance, "$mfactor")?;
        let sign = f64::from(self.get_int_param(ParamScope::Model, "type")?);
        Ok(sign * self.get_opvar(native)? * copies)
    }

    pub(super) fn mos_currents(&mut self, bias: &[f64], time: f64, flags: u32) -> Result<[f64; 4]> {
        let roles = self.lib.mos_roles(&self.model().name)?;
        self.separate_pins(bias, |a, v| {
            let rows = roles
                .dgsb
                .map(|index| a.scatter.node_mapping[index] as usize);
            if rows.iter().any(|&row| row >= a.active_nodes()) {
                return Err(invalid("collapsed MOS current terminal"));
            }
            let stamp = a.eval(v, time, flags)?;
            Ok(rows.map(|row| stamp.f[row]))
        })
    }

    // Level 9 and VBIC 1.3 smooth the weak avalanche multiplier A at
    // different voltages. Convert only this term, including its derivative.
    // The circuit itself always uses the unmodified DSO.
    fn avalanche_difference(
        &mut self,
        vbc: f64,
        rise: f64,
        ic: f64,
        go: f64,
    ) -> Result<(f64, f64)> {
        let t = self.temperature + rise + self.get_real_param(ParamScope::Instance, "trise")?;
        let mut model = |k| self.get_real_param(ParamScope::Model, k);
        let tn = model("tnom")? + 273.15;
        let av1 = model("avc1")?;
        let av2 = model("avc2")? * (1. + (t - tn) * model("tavc")?);
        let m = model("mc")?;
        let pc = model("pc")?;
        let ratio = t / tn;
        let vt = 8.617333262e-5 * t;
        let p0 = 2. * vt * ((pc * ratio / (2. * vt)).sinh() * 2.).ln();
        let p = p0 - 3. * vt * ratio.ln() - model("eaic")? * (ratio - 1.);
        let potential = p + 2. * vt * (0.5 * (1. + (1. + 4. * (-p / vt).exp()).sqrt())).ln();
        let multiplier = |floor: f64| {
            let x = potential - vbc - floor;
            let norm = x.hypot(0.1);
            let u = floor + 0.5 * (norm + x);
            let exponent = -av2 * u.powf(m - 1.);
            let a = av1 * exponent.exp();
            (
                a * u,
                -0.5 * a * (1. + x / norm) * (1. + (m - 1.) * exponent),
            )
        };
        let (old, slope) = multiplier(0.);
        let (new, tangent) = multiplier((0.02 * (av2 + 1.)).powf(1. / (1.01 - m)));
        let transport = ic / (1. + new);
        Ok((
            (old - new) * transport,
            (old - new) * go + (slope - tangent) * transport,
        ))
    }

    pub(super) fn vbic_opvars<const N: usize>(
        &mut self,
        bias: &[f64],
        time: f64,
        names: [&str; N],
    ) -> Result<[Option<f64>; N]> {
        self.separate_pins(bias, |a, v| {
            let [_, _, _, _, dt, _, ci, bx, bi, ei, bp, si, xf1, xf2] =
                std::array::from_fn(|i| a.scatter.node_mapping[i] as usize);
            if [ci, bx, bi, ei, bp, si, xf1, xf2]
                .iter()
                .any(|&i| i >= v.len())
            {
                return Err(invalid("unexpected grounded VBIC internal node"));
            }
            // Level 9 reports junction voltages in the model's orientation.
            let sign = f64::from(a.get_int_param(ParamScope::Model, "type")?);
            let vbe = sign * (v[bi] - v[ei]);
            let vbc = sign * (v[bi] - v[ci]);
            let dc = a.eval(v, time, ANALYSIS_DC | ANALYSIS_STATIC)?;
            let [ic, ib, ie, is] = std::array::from_fn(|i| dc.f[i]);
            let ac = a.eval(v, time, ANALYSIS_AC)?;
            let entry = |row, col| {
                let mut y = [0., 0.];
                for (i, &(r, c)) in ac.scatter.jacobian.iter().enumerate() {
                    if (r as usize, c as usize) == (row, col) {
                        y[0] += ac.jr[i];
                        y[1] += ac.jq[i];
                    }
                }
                y
            };
            // VBIC 1.3 separates forward transport via xf1 = xf2 = Itzf
            // at DC. Eliminate that delay before differentiating Itzf-Itzr
            // with respect to the independent intrinsic Vbei and Vbci.
            let g = |r, c| entry(r, c)[0];
            let forward = |col| g(xf1, col) / g(xf1, xf2);
            let gm_f = -g(ei, xf2) * forward(ei);
            let go_f = -g(ei, xf2) * forward(ci);
            let reverse_bc = -g(ei, ci);
            let reverse_be_plus_base = -g(ei, bi) + reverse_bc;
            let gx = -g(bi, bx);
            let avalanche = g(bi, xf2) * forward(ci);
            let cap = |r, c| -entry(r, c)[1];
            let cbe = cap(bi, ei);
            let cbc = cap(ci, bi);
            let cbep = cap(bx, bp);
            let cbcp = cap(si, bp);
            // Irbi = (Vbx - Vbi)*qb*Gbi. Null its drop to remove dqb
            // from the base row without disturbing either junction bias.
            let mut base = v.to_vec();
            base[bx] = v[bi];
            let stamp = a.eval(&base, time, ANALYSIS_DC | ANALYSIS_STATIC)?;
            let base_g = |col| {
                stamp
                    .scatter
                    .jacobian
                    .iter()
                    .zip(stamp.jr)
                    .filter_map(|(&(r, c), &x)| {
                        ((r as usize, c as usize) == (bi, col)).then_some(-x)
                    })
                    .sum::<f64>()
            };
            let gpi = base_g(ei);
            let gmu = base_g(ci) + avalanche;
            let gm = gm_f + reverse_be_plus_base - gpi;
            let go = go_f - reverse_bc;
            let (ic, ib, gmu) = if avalanche != 0. {
                let rise = v.get(dt).copied().unwrap_or_default();
                let (delta_i, delta_g) = a.avalanche_difference(vbc, rise, sign * ic, go)?;
                (ic + sign * delta_i, ib - sign * delta_i, gmu - delta_g)
            } else {
                (ic, ib, gmu)
            };
            let ratio = |n, d| if d == 0. { 0. } else { n / d };
            let ft = ratio(gm, std::f64::consts::TAU * (cbe + cbc + cbep + cbcp));
            let values = [
                gm,
                go,
                gmu,
                gpi,
                gx,
                vbe,
                vbc,
                ib,
                ic,
                cbe,
                cbc,
                cbep,
                cbcp,
                ie,
                is,
                vbe - vbc,
                ratio(ic, ib),
                cbe,
                cbc,
                ft,
            ];
            let outputs = names.map(|name| {
                VBIC.iter()
                    .position(|v| v.eq_ignore_ascii_case(name))
                    .map(|i| values[i])
            });
            if outputs.iter().flatten().any(|x| !x.is_finite()) {
                return Err(invalid("non-finite VBIC operating point"));
            }
            Ok(outputs)
        })
    }
}

/// Isothermal AC Jacobians, in physical pin order followed by private slots.
/// The external node numbers retain ties and ground, the matrices do not.
pub struct PinStamp {
    pub pins: Vec<String>,
    pub nodes: Vec<u32>,
    pub g: Vec<f64>,
    pub c: Vec<f64>,
}

// For an implicit equation d(delta x)/dt = 0 the response is exactly zero
// at every nonzero frequency, hence also in the low-frequency limit. Check
// the actual AC stamp: even a weak return or a charge input changes the law.
fn held_integral(ac: &InstanceEvalOutput<'_>, row: u32) -> bool {
    let mut storage = 0.;
    for (k, &(r, col)) in ac.scatter.jacobian.iter().enumerate() {
        if r != row {
            continue;
        }
        if ac.jr[k] != 0. || (col != row && ac.jq[k] != 0.) {
            return false;
        }
        if col == row {
            storage += ac.jq[k];
        }
    }
    storage.is_finite() && storage != 0. && ac.f[row as usize] == 0.
}

impl OsdiArena {
    pub fn pin_stamp(&mut self, bias: &[f64]) -> Result<PinStamp> {
        self.pin_stamp_at(bias, 0., self.gmin)
    }

    /// Sample a model's own channel derivative without the simulator shunt.
    /// A descriptor without this output needs a separate terminal probe.
    pub fn channel_gds(&mut self, bias: &[f64], time: f64) -> Result<Option<f64>> {
        if !self.model().outputs.contains_key("gds") {
            return Ok(None);
        }
        let image = self.snapshot();
        let result = (|| {
            self.eval_with_gmin(bias, time, ANALYSIS_DC | ANALYSIS_STATIC, 0.)?;
            self.get_opvar("gds").map(Some)
        })();
        self.restore(&image)?;
        result
    }

    /// Keep terminal ties separate at the requested bias, time and shunt.
    pub fn pin_stamp_at(&mut self, bias: &[f64], time: f64, gmin: f64) -> Result<PinStamp> {
        use crate::SlotClass;
        let count = self.scatter.terminals.len().min(self.model().terminals);
        let mut ports: Vec<_> = (0..count)
            .filter(|&i| self.model().node_class[i] != SlotClass::Thermal)
            .collect();
        let mut pins: Vec<_> = ports
            .iter()
            .map(|&i| self.node_names()[i].clone())
            .collect();
        if let Ok(roles) = self.lib.mos_roles(&self.model().name)
            && roles.dgsb.iter().all(|i| ports.contains(i))
        {
            ports.sort_by_key(|i| roles.dgsb.iter().position(|p| p == i).unwrap_or(4));
            pins = ports
                .iter()
                .map(|&i| self.node_names()[i].clone())
                .collect();
            for (p, name) in pins.iter_mut().zip(["d", "g", "s", "b"]) {
                *p = name.into();
            }
        }
        let nodes = ports.iter().map(|&i| self.scatter.terminals[i]).collect();
        self.separate_pins(bias, |a, v| {
            let mut order = vec![usize::MAX; v.len()];
            for (p, &i) in ports.iter().enumerate() {
                let slot = order
                    .get_mut(a.scatter.node_mapping[i] as usize)
                    .ok_or_else(|| invalid("grounded descriptor pin"))?;
                if *slot != usize::MAX {
                    return Err(invalid("collapsed descriptor pins"));
                }
                *slot = p;
            }
            // Use the separated pin map, since undoing ties can renumber
            // private states. Omit both the row and column of a held state.
            let mut fixed: Vec<_> = a
                .model()
                .implicit_states
                .iter()
                .map(|&node| a.scatter.node_mapping[node])
                .filter(|&row| a.scatter.slot_class.get(row as usize) == Some(&SlotClass::Internal))
                .collect();
            let ac = a.eval_with_gmin(v, time, ANALYSIS_AC, gmin)?;
            fixed.retain(|&row| held_integral(&ac, row));
            let mut n = ports.len();
            for (i, (slot, class)) in order.iter_mut().zip(&ac.scatter.slot_class).enumerate() {
                if *slot == usize::MAX
                    && !matches!(class, SlotClass::Thermal | SlotClass::SmallSignal)
                    && !fixed.contains(&(i as u32))
                {
                    *slot = n;
                    n += 1;
                }
            }
            let mut g = vec![0.; n * n];
            let mut c = vec![0.; n * n];
            for (k, &(row, col)) in ac.scatter.jacobian.iter().enumerate() {
                if let (Some(&i), Some(&j)) = (order.get(row as usize), order.get(col as usize))
                    && i < n
                    && j < n
                {
                    g[i * n + j] += ac.jr[k];
                    c[i * n + j] += ac.jq[k];
                }
            }
            Ok(PinStamp { pins, nodes, g, c })
        })
    }
}
