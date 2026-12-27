//! Single-supply Liberty power. The DC solve and the transient meter both
//! use the current into the positive terminal of vrail (delivered power
//! is -VDD * I(vrail)). Input drivers belong to the preceding cells.

use super::{engine::Trace, verify::Probe, Result, Spec};
use std::fmt::Write;
use zams_cli::pdk_install::{hex, sha256_bytes};

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum PowerMode {
    Legacy,
    RailNw,
    RailUw,
}

impl PowerMode {
    pub(super) fn rail(spec: &Spec, source: &str, unit: Option<&str>) -> Result<Self> {
        if spec.mac.is_some() {
            return Err("--power requires a single-supply standard cell".into());
        }
        // Spec::parse validates the value and range, but otherwise defaults
        // to 1 V. Require a declared rail for the full-swing subtraction.
        if !crate::config_lines(source)
            .any(|(_, line)| line.split_once('=').is_some_and(|(k, _)| k.trim() == "vdd"))
        {
            return Err("missing vdd in --power characterization spec".into());
        }
        match unit {
            None | Some("1nW") => Ok(Self::RailNw),
            Some("1uW") => Ok(Self::RailUw),
            Some(_) => Err("--power-unit must be 1nW or 1uW".into()),
        }
    }

    pub(super) fn leakage_scale(self) -> f64 {
        match self {
            Self::Legacy | Self::RailNw => 1e9,
            Self::RailUw => 1e6,
        }
    }

    pub(super) fn header(self, out: &mut String, spec: &Spec) {
        let vdd = spec.rails[0];
        let unit = if self == Self::RailUw { "1uW" } else { "1nW" };
        writeln!(
            out,
            "  leakage_power_unit : \"{unit}\";\n  capacitive_load_unit (1,pf);\n  nom_voltage : {vdd};"
        )
        .unwrap();
        if self != Self::Legacy && spec.corner.is_none() {
            // OpenSTA uses the default operating voltage to compute
            // switching power. nom_voltage alone leaves it at zero.
            writeln!(
                out,
                "  operating_conditions (nominal) {{ voltage : {vdd}; }}"
            )
            .unwrap();
            out.push_str("  default_operating_conditions : nominal;\n");
        }
    }

    pub(super) fn dc_power(self, vdd: f64, current: f64) -> Result<f64> {
        let rail = -vdd * current;
        if self != Self::Legacy && rail < 0. {
            return Err(format!("invalid VDD leakage power {rail:e} W").into());
        }
        Ok(rail)
    }

    /// Bench::transient integrates -VDD * I(vrail) on each accepted dense
    /// step. The initial and final DC baselines split at the input midpoint.
    /// A rising output draws C*VDD^2 from the supply (half is stored and
    /// half dissipated). Discharge draws no additional load energy from VDD.
    /// Preserve signed internal energy, including capacitive feedthrough.
    pub(super) fn internal(
        self,
        spec: &Spec,
        job: Probe,
        trace: &Trace,
        leakage: f64,
        measured_swing: f64,
    ) -> Result<f64> {
        let vdd = spec.rails[0];
        let swing = if self == Self::Legacy {
            measured_swing
        } else {
            // A 99% swing can still leave significant charging current.
            // Require stability to 0.01% of VDD over the last tenth of
            // the requested settling interval, including its left edge.
            let &(stop, end) = trace.output.last().ok_or("missing output waveform")?;
            let start = trace
                .output
                .partition_point(|p| p.0 < stop - 0.1 * spec.settle);
            if trace.output[start.saturating_sub(1)..]
                .iter()
                .any(|p| (p.1 - end).abs() > 1e-4 * vdd)
            {
                return Err(crate::Exit::Inconclusive
                    .error("unsettled power measurement, increase settle_ps"));
            }
            vdd
        };
        let load = if job.rise { job.load * vdd * swing } else { 0. };
        Ok(trace.energy - leakage - load)
    }
}

#[derive(Default)]
pub(super) struct Balance {
    max_relative_error: f64,
}

impl Balance {
    /// Check a complete cycle in the precision and units of the Liberty
    /// tables. Internal energy in this library is pF * V^2 = pJ, independent
    /// of the static leakage unit. Only the rise pays for the external load.
    pub(super) fn cycle(
        &mut self,
        vdd: f64,
        load: f64,
        supply: f64,
        internal: [f64; 2],
    ) -> Result<()> {
        let mut accounted = load * vdd * vdd;
        for value in internal {
            accounted += format!("{:.14e}", value * 1e12).parse::<f64>()? * 1e-12;
        }
        let residual = (supply - accounted).abs();
        let relative = if residual == 0. {
            0.
        } else {
            residual / supply.abs()
        };
        if !relative.is_finite() || relative > 1e-6 {
            return Err(format!(
                "Liberty cycle at {load:e} F drew {supply:e} J but tables account for {accounted:e} J"
            ).into());
        }
        self.max_relative_error = self.max_relative_error.max(relative);
        Ok(())
    }

    pub(super) fn fields(&self, library: &str) -> String {
        let digest = hex(&sha256_bytes(library.as_bytes()));
        format!(
            r#""liberty_sha256":"{digest}","max_cycle_relative_error":{:?},"#,
            self.max_relative_error
        )
    }
}
