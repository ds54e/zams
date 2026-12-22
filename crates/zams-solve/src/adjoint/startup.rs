use crate::adjoint::{StartupPartial, TransientParameter};
use crate::circuit::{
    sens::Device, voltage, Circuit, Equation, EvalMode, JumpCharge, Result, GROUND,
};

impl Circuit {
    /// Recover the outgoing rates that the forward jump discards after
    /// solving for the projected state. Use the same differentiated KCL,
    /// including source slopes, explicit charge rates and floating groups.
    pub(crate) fn startup_rates(&self, t: f64, x: &[f64]) -> Result<Vec<f64>> {
        let charge = self.charges_at(t, x)?;
        let mut w = self.workspace.lock().unwrap();
        w.mode = EvalMode::SAMPLE;
        w.stamp(self, t, x, Equation::Differentiated(&[]));
        if let Some(e) = w.native_error.take() {
            return Err(e);
        }
        w.floating_groups.clear();
        let mut trial =
            self.differentiated_trial(t, x, JumpCharge::fixed(&charge), &mut w, true)?;
        if !w.floating_groups.is_empty() {
            return Err(crate::api::AmsError::FloatingChargeGroupAdjoint);
        }
        Ok(trial.split_off(x.len()))
    }

    // Match the state dependence of transient_derivative. A fast ramp
    // elsewhere in the circuit must not set the probe size for this device.
    pub(crate) fn startup_partial(
        &self,
        param: &TransientParameter,
        rates: &[f64],
    ) -> StartupPartial {
        let name = match param {
            TransientParameter::Osdi(p) => {
                // Leave invalid instance diagnostics to transient_stencil.
                let Some(layout) = self.core.layouts.get(p.instance) else {
                    return StartupPartial::Constant;
                };
                return StartupPartial::Nonlinear(
                    layout.rows().iter().map(|&i| (i, rates[i])).collect(),
                );
            }
            TransientParameter::Primitive(name) => name.to_ascii_lowercase(),
        };
        if self.core.named_sources.contains_key(&name)
            || name
                .strip_suffix(".dc")
                .is_some_and(|n| self.core.named_sources.contains_key(n))
        {
            return StartupPartial::Constant;
        }
        let Some((base, _)) = name.rsplit_once('.').filter(|&(_, suffix)| suffix != "rs") else {
            return StartupPartial::Linear;
        };
        for (key, device) in &self.core.sens_devices {
            let Device::Diode { index, .. } = device else {
                continue;
            };
            if key == base {
                // The intrinsic diode only sees the junction voltage difference.
                let d = &self.core.diodes[*index];
                let (p, n) = if d.p == GROUND {
                    (d.n, d.p)
                } else {
                    (d.p, d.n)
                };
                let dv = voltage(rates, p) - voltage(rates, n);
                return StartupPartial::Nonlinear(vec![(p.0, dv)]);
            }
        }
        StartupPartial::Linear
    }
}
