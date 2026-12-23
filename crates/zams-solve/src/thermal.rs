//! Die temperature rises (K), heat currents (W) and unlimited DC power audit.
use super::*;
use zams_osdi::{abi, OsdiArena, ParamScope, SlotClass};

#[derive(Default, Clone, Debug)]
pub(super) struct Die {
    pub nodes: std::collections::BTreeSet<Node>,
    pub resistors: Vec<(Node, Node, f64)>,
    pub capacitors: Vec<(Node, Node, f64)>,
    pub tc1: f64,
}
impl CircuitBuilder {
    /// Allocate a die tile. Ground denotes the ambient reference.
    pub fn thermal_node(&mut self, name: &str) -> Node {
        let n = self.node(name);
        if n != GROUND && self.die.nodes.insert(n) && self.die.nodes.len() > 512 {
            self.invalid_device
                .get_or_insert_with(|| error("die tile limit (512) exceeded"));
        }
        n
    }
    fn check_die(&self, p: Node, n: Node, value: f64) -> Result<()> {
        if p == n
            || !value.is_finite()
            || value <= 0.
            || ![p, n]
                .iter()
                .all(|i| *i == GROUND || self.die.nodes.contains(i))
        {
            return Err(error(
                "expected distinct thermal terminals and a positive finite value",
            ));
        }
        Ok(())
    }
    /// K/W. Returns the zero-based `rth[index]` sensitivity index.
    pub fn rth(&mut self, p: Node, n: Node, r: f64) -> Result<usize> {
        self.check_die(p, n, r)?;
        if !r.recip().is_finite() {
            return Err(error("thermal conductance overflow"));
        }
        self.stamp_vccs(p, n, p, n, r.recip());
        self.die.resistors.push((p, n, r));
        Ok(self.die.resistors.len() - 1)
    }
    /// J/K, stamped directly into the charge matrix.
    pub fn cth(&mut self, p: Node, n: Node, c: f64) -> Result<()> {
        self.check_die(p, n, c)?;
        self.stamp_capacitor(p, n, c);
        self.die.capacitors.push((p, n, c));
        Ok(())
    }
    /// Mark a wire analysis using one-way temperature correction (1/K).
    pub fn wire_tc1(&mut self, tc1: f64) -> Result<()> {
        if !tc1.is_finite() {
            return Err(error("invalid wire tc1"));
        }
        self.die.tc1 = tc1;
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ThermalStatus {
    Modeled,
    Partial,
    Disabled,
    NotModeled,
}
impl ThermalStatus {
    pub fn label(self) -> &'static str {
        match self {
            Self::Modeled => "modeled",
            Self::Partial => "partial",
            Self::Disabled => "disabled",
            Self::NotModeled => "not modeled",
        }
    }
}
#[derive(Debug)]
pub struct ThermalAudit {
    pub instance: String,
    pub status: ThermalStatus,
    pub delta_t: Option<f64>,
    pub electrical_w: Option<f64>,
    pub thermal_w: Option<f64>,
}
impl ThermalAudit {
    pub fn balanced(&self) -> Option<bool> {
        let p = self.electrical_w?;
        Some((p - self.thermal_w?).abs() <= (1e-9 * p.abs()).max(1e-11))
    }
    fn absent(instance: String, status: ThermalStatus) -> Self {
        Self {
            instance,
            status,
            delta_t: None,
            electrical_w: None,
            thermal_w: None,
        }
    }
}
fn setting(a: &mut OsdiArena, key: &str) -> Option<f64> {
    [ParamScope::Instance, ParamScope::Model]
        .into_iter()
        .find_map(|s| {
            a.get_int_param(s, key)
                .map(f64::from)
                .or_else(|_| a.get_real_param(s, key))
                .ok()
        })
}
fn power(a: &mut OsdiArena, bias: &[f64]) -> Result<(f64, f64)> {
    let saved = a.snapshot();
    let result = a
        .eval(bias, 0., abi::ANALYSIS_DC | abi::ANALYSIS_STATIC)
        .map(|stamp| {
            let (mut electrical, mut heat) = (0., 0.);
            for ((&u, &f), class) in bias.iter().zip(stamp.f).zip(&stamp.scatter.slot_class) {
                match class {
                    SlotClass::Terminal => electrical += u * f,
                    SlotClass::Thermal => heat += f,
                    _ => {}
                }
            }
            (electrical, heat)
        });
    a.restore(&saved).map_err(native_error)?;
    result.map_err(native_error)
}

fn inspect(a: &mut OsdiArena, x: &[f64], instance: String) -> Result<ThermalAudit> {
    use ThermalStatus::*;
    if !a.scatter().has_thermal {
        return Ok(ThermalAudit::absent(instance, NotModeled));
    }
    let flsh = setting(a, "flsh");
    let map = a.scatter();
    let Some(t) = map.slot_class.iter().position(|&s| s == SlotClass::Thermal) else {
        return Ok(ThermalAudit::absent(instance, Disabled));
    };
    if !map.thermal_ground_requests.is_empty()
        || flsh == Some(0.)
        || setting(a, "sw_et") == Some(0.)
    {
        return Ok(ThermalAudit::absent(instance, Disabled));
    }
    let mut v: Vec<_> = a
        .scatter()
        .local_to_external
        .iter()
        .map(|&i| x[i as usize])
        .collect();
    let delta_t = Some(v[t]);
    let (electrical, f) = power(a, &v)?;
    for (u, &class) in v.iter_mut().zip(&a.scatter().slot_class) {
        if class != SlotClass::Thermal {
            *u = 0.;
        }
    }
    let heat = power(a, &v)?.1 - f;
    if !electrical.is_finite() || !heat.is_finite() {
        return Err(error("nonfinite device power"));
    }
    // Some models leave the thermal port connected but gate off dissipation.
    // An unbiased device alone cannot distinguish this from enabled heating.
    if heat == 0. && electrical != 0. {
        return Ok(ThermalAudit::absent(instance, Disabled));
    }
    Ok(ThermalAudit {
        instance,
        status: if flsh == Some(1.) { Partial } else { Modeled },
        delta_t,
        electrical_w: Some(electrical),
        thermal_w: Some(heat),
    })
}
impl Circuit {
    pub(super) fn thermal_axis(&self, key: &str) -> Option<ThermalAxis> {
        let index = |prefix: &str| {
            key.strip_prefix(prefix)?
                .strip_suffix(']')?
                .parse::<usize>()
                .ok()
        };
        let (p, n, r) = if let Some(i) = index("rth[") {
            *self.core.die.resistors.get(i)?
        } else {
            let p = Node(index("p_inj[")?);
            if !self.core.die.nodes.contains(&p) {
                return None;
            }
            (p, GROUND, 0.)
        };
        Some(ThermalAxis {
            rows: (self.residual_row(p), self.residual_row(n)),
            p,
            n,
            r,
        })
    }
    pub(crate) fn check_wire_adjoint(&self) -> Result<()> {
        if self.core.die.tc1 != 0. {
            return Err(error("adjoint unavailable with one-way wire tc1 feedback"));
        }
        Ok(())
    }
    /// Solve and polish DC before probing the native residuals. The zero-drive
    /// probe retains all temperature rises and never advances device state.
    pub fn thermal_audit(&self, backend: &Backend) -> Result<Vec<ThermalAudit>> {
        self.with_sweep_state(|c| {
            let mut x = c.operating_point(None, None, backend)?;
            let mut w = c.workspace.lock().unwrap();
            let mut rows: Vec<_> = (0..c.core.bjts.len())
                .map(|i| ThermalAudit::absent(format!("bjt[{i}]"), ThermalStatus::NotModeled))
                .collect();
            let mut names = vec![None; c.core.recipes.len()];
            for (name, device) in &c.core.sens_devices {
                match device {
                    sens::Device::Osdi(i) => names[*i] = Some(name.clone()),
                    sens::Device::Mos1(..) | sens::Device::Diode { .. } => rows.push(
                        ThermalAudit::absent(name.clone(), ThermalStatus::NotModeled),
                    ),
                    _ => {}
                }
            }
            if !c.core.die.nodes.is_empty() && c.traits().nonlinear() {
                x = c
                    .refine_nonlinear_dc(
                        0.,
                        &x,
                        backend,
                        DcTerms::CLEAN,
                        &mut w,
                        dc::ResidualCheck::Audit,
                    )?
                    .ok_or_else(|| error("thermal audit Newton polish did not converge"))?;
            }
            if let Some(native) = &w.native {
                for (i, a) in native.pool.lock().unwrap().devices.iter_mut().enumerate() {
                    rows.push(inspect(
                        a,
                        &x,
                        names[i].take().unwrap_or_else(|| format!("osdi[{i}]")),
                    )?);
                }
            }
            Ok(rows)
        })
    }
}

pub(super) struct ThermalAxis {
    pub rows: (Node, Node),
    pub r: f64,
    p: Node,
    n: Node,
}
impl ThermalAxis {
    /// dF/dP = -1. A resistance has dF/dR = -(Tp-Tn)/R².
    pub fn residual(&self, x: &[f64]) -> f64 {
        if self.r == 0. {
            -1.
        } else {
            (voltage(x, self.n) - voltage(x, self.p)) / self.r / self.r
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{adjoint::TransientParameter, CheckpointSchedule, Config, Simulator};

    fn heater(r: f64, power: f64, fault: bool) -> Result<(Circuit, Node, Node)> {
        let mut b = CircuitBuilder::with_mock_model("et")?;
        let p = b.node("p");
        let t = b.thermal_node("die");
        let i = b.voltage(p, GROUND, Source::Dc(2.));
        b.add_osdi_instance(
            "et",
            &[],
            &[],
            &[("fault".into(), f64::from(fault))],
            &[p, GROUND, t],
            27.,
        )?;
        b.record_sens_primitive("n1", 'n', None);
        b.rth(t, GROUND, r)?;
        b.current(GROUND, t, Source::Dc(power));
        Ok((b.build()?, i, t))
    }
    #[test]
    fn et_mock_energy_and_adjoint() -> Result<()> {
        let (c, i, t) = heater(500., 0., false)?;
        let report = c.thermal_audit(&Backend::Auto)?;
        let a = &report[0];
        assert_eq!(a.status, ThermalStatus::Modeled);
        assert!(a.electrical_w.unwrap() > 0.004);
        assert_eq!(a.balanced(), Some(true));
        let solve = |r, p| -> Result<f64> {
            Ok(heater(r, p, false)?
                .0
                .operating_point(None, None, &Backend::Auto)?[i.0])
        };
        let dr = (solve(500.05, 0.)? - solve(499.95, 0.)?) / 0.1;
        let dp = (solve(500., 1e-6)? - solve(500., -1e-6)?) / 2e-6;
        let axes = [("rth[0]".to_string(), dr), (format!("p_inj[{}]", t.0), dp)];
        for fault in [false, true] {
            let table = heater(500., 0., fault)?
                .0
                .dc_sensitivity((i, GROUND), &Backend::Auto)?;
            for (name, expected) in &axes {
                let j = table
                    .parameters
                    .iter()
                    .position(|(k, _)| k == name)
                    .unwrap();
                let d = table.points[0].derivatives[j].re;
                assert_eq!(
                    (d / expected - 1.).abs() <= 1e-6,
                    !fault,
                    "{name} {d} vs {expected}"
                );
            }
        }
        let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
        let params = axes
            .clone()
            .map(|(name, _)| TransientParameter::Primitive(name));
        let result = crate::checkpointed_transient_sensitivity(
            &mut sim,
            1e-10,
            i,
            &params,
            CheckpointSchedule::new(4)?,
        )?;
        for (g, (_, expected)) in result.gradients.iter().zip(axes) {
            assert!(
                (g.derivative / expected - 1.).abs() <= 1e-6,
                "{g:?} vs {expected}"
            );
        }
        Ok(())
    }
    #[test]
    fn die_rc_is_thermal() -> Result<()> {
        // Two 2 V heaters share a junction tile and a second package tile.
        let mut coupled = CircuitBuilder::with_mock_model("et")?;
        coupled.rshunt = Some(1.);
        coupled.cshunt = Some(1.);
        coupled.gmin = Some(1e-4);
        let p = coupled.node("p");
        coupled.voltage(p, GROUND, Source::Dc(2.));
        let j = coupled.thermal_node("j");
        let case = coupled.thermal_node("case");
        for _ in 0..2 {
            coupled.add_osdi_instance("et", &[], &[], &[], &[p, GROUND, j], 27.)?;
        }
        coupled.rth(j, case, 100.)?;
        coupled.rth(case, GROUND, 200.)?;
        coupled.cth(j, GROUND, 1e-8)?;
        coupled.cth(case, GROUND, 2e-8)?;
        let mut pair = coupled.build()?;
        assert!(!pair.core.gmin_nodes.contains(&j) && !pair.core.gmin_nodes.contains(&case));
        assert!(pair.core.resistors.is_empty());
        let x = pair.operating_point(None, None, &Backend::Auto)?;
        let tj = 0.008 / (0.002 + 1. / 300. - 0.00016);
        assert!((x[j.0] - tj).abs() < 1e-9 && (x[case.0] - tj * 2. / 3.).abs() < 1e-9);
        let audit = pair.thermal_audit(&Backend::Auto)?;
        assert_eq!(audit.len(), 2);
        assert!(audit.iter().all(|d| d.balanced() == Some(true)));

        // No native arena is available to allocate the charge-tolerance array.
        let mut b = CircuitBuilder::new();
        b.rshunt = Some(1.);
        b.cshunt = Some(1.);
        b.gmin = Some(0.1);
        let a = b.thermal_node("a");
        let t = b.thermal_node("t");
        b.rth(a, t, 100.)?;
        b.rth(t, GROUND, 200.)?;
        b.cth(a, t, 1e-8)?;
        b.cth(t, GROUND, 2e-8)?;
        b.current(GROUND, a, Source::Dc(0.01));
        b.current(GROUND, t, Source::Dc(0.02));
        b.wire_tc1(0.004)?;
        let mut c = b.build()?;
        let x = c.operating_point(None, None, &Backend::Auto)?;
        assert!((x[a.0] - 7.).abs() < 1e-12 && (x[t.0] - 6.).abs() < 1e-12);
        assert!(c.core.resistors.is_empty() && c.core.capacitors.len() == 2);
        assert_eq!(c.thermal_charge_atol(a.0), thermal_energy_tolerance(1e-8));
        assert!(c.dc_sensitivity((t, GROUND), &Backend::Auto).is_err());
        assert!(c.check_checkpointed_adjoint().is_err());
        let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
        sim.advance(1e-9)?;
        assert!((sim.x[t.0] - 6.).abs() < 1e-9);
        Ok(())
    }
}
