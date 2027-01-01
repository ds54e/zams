//! Element capabilities shared by the SPICE, Verilog-A and solver front ends.
//! Classify only elaborated elements so inactive declarations do not veto a run.
use std::fmt;

#[derive(Clone, Copy, Debug)]
pub enum Kind {
    TransmissionLine,
    DiscreteSwitch,
    SmoothSwitch,
    TransportDelay,
    Jfet,
    FoundryDiode,
    Mos1,
    BuiltinBsim4,
    Bjt,
    BjtExcessPhase,
    Laplace,
    Delay,
    Improper,
    Unstable,
    MultipleOrigin,
    Pspice,
    Freq,
    Nport,
    Truncated,
    Pwl,
    ShootingPwl,
    TableModel,
    SharedNoise,
    VoltageLoop,
    SingularFlux,
}

pub struct Element<'a> {
    pub kind: Kind,
    pub name: &'a str,
    pub origin: Option<&'a dyn fmt::Display>,
}

#[derive(Debug)]
pub struct Refusal {
    pub code: &'static str,
    pub element: String,
    pub origin: Option<String>,
    pub analysis: String,
    pub hint: &'static str,
}

impl fmt::Display for Refusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if let Some(site) = &self.origin {
            write!(f, "{site}: ")?;
        }
        write!(
            f,
            "{} element={} analysis={} {}",
            self.code, self.element, self.analysis, self.hint
        )
    }
}
impl std::error::Error for Refusal {}

pub fn support(e: Element<'_>, analysis: &str) -> Result<(), Refusal> {
    use Kind::*;
    let (code, hint) = match (e.kind, analysis) {
        (TransmissionLine, "pss" | "pac") => ("TLINE_UNSUPPORTED","forced shooting does not support transmission lines"),
        (TransmissionLine, "trannoise") => ("TLINE_UNSUPPORTED", "transient noise does not support lossy transmission lines"),
        (DiscreteSwitch,"pss" | "pac" | "pnoise") => ("SWITCH_UNSUPPORTED","shooting does not support discrete switches, use pss --poincare for event shooting"),
        (SmoothSwitch, "pss" | "pac" | "pnoise") => ("SWITCH_UNSUPPORTED", "shooting does not support switches with negative hysteresis"),
        (TransportDelay, "pss" | "pac" | "pnoise") => ("TD_UNSUPPORTED", "shooting does not support transport delay (TD)"),
        (TransportDelay, "pz") => ("TD_UNSUPPORTED", "pole-zero analysis requires a lumped G+sC model without transport delay (TD)"),
        (TransportDelay, "sens" | "dcmatch" | "acmatch" | "noise-sens" | "tran-sens") => ("TD_UNSUPPORTED", "transport delay (TD) parameter sensitivity is unsupported"),
        (TransportDelay, "tranmatch") => ("TD_UNSUPPORTED", "transient mismatch adjoints do not support transport delay (TD)"),
        (BuiltinBsim4, "noise-sens") => ("BSIM4_UNSUPPORTED", "BSIM4 parameter sensitivities require bsim4_ecl.osdi"),
        (Jfet, "sens" | "acmatch" | "noise-sens") => ("JFET_UNSUPPORTED", "JFET small-signal sensitivity is unsupported"),
        (FoundryDiode, "sens") => ("DIODE_UNSUPPORTED", "foundry diode parameter sensitivity is unsupported"),
        (Mos1,"pnoise") => ("MOS1_UNSUPPORTED","built-in level-1 MOS (MOS1) does not support periodic or transient noise"),
        (Bjt | BjtExcessPhase,"sens") => ("BJT_UNSUPPORTED","BJT parameter sensitivity is unsupported"),
        (BjtExcessPhase,"pss" | "pac" | "pnoise" | "hbnoise" | "trannoise" | "acmatch" | "noise-sens") => ("BJT_PTF_UNSUPPORTED","nonzero BJT PTF excess phase is unsupported"),
        (TransmissionLine, "pz") => ("TLINE_UNSUPPORTED", "pole-zero analysis requires a lumped G+sC model without delays or scattering channels"),
        (TransmissionLine, "sens") => ("TLINE_UNSUPPORTED", "Tline parameter sensitivity is unsupported"),
        (TransmissionLine, "tran-sens") => ("TLINE_UNSUPPORTED", "transmission lines are unsupported in transient sensitivity"),
        (TransmissionLine, "tranmatch") => ("TLINE_UNSUPPORTED", "transient mismatch adjoints do not support transmission lines"),
        (TransmissionLine, "noise-sens") => ("TLINE_UNSUPPORTED", "transmission lines are unsupported in noise sensitivity"),
        (DiscreteSwitch | SmoothSwitch,"hb" | "hbmatch") => ("SWITCH_UNSUPPORTED", "harmonic balance does not support switches"),
        (Delay, _) => ("LAPLACE_TD_UNSUPPORTED", "TD on LAPLACE is unsupported"),
        (Improper, _) => ("LAPLACE_IMPROPER", "LAPLACE requires a proper transfer with degree 0 <= m <= n <= 8"),
        (MultipleOrigin, _) => ("LAPLACE_UNSTABLE", "LAPLACE denominator has multiple poles at the origin"),
        (Unstable, _) => ("LAPLACE_UNSTABLE", "LAPLACE denominator cannot be certified strictly stable (Routh-Hurwitz)"),
        (Pspice, _) => ("LAPLACE_PSPICE_UNSUPPORTED", "use LAPLACE p n numerator / denominator in ascending powers of s"),
        (Freq, _) => ("FREQ_TABLE_UNSUPPORTED", "E/G/B FREQ tables require an explicit transfer function"),
        (Nport, "pstb" | "pz" | "trannoise" | "noise-sens" | "dcmatch" | "acmatch" | "tranmatch" | "stbmatch") =>
            ("NPORT_UNSUPPORTED", "passive nport scattering is unsupported in this analysis"),
        (Truncated, _) => ("NPORT_HB_TRUNCATED", "omitted AC drive exceeds 1% RMS, increase --harmonics"),
        (Nport, "shooting") => ("NPORT_METHOD_UNSUPPORTED", "nport requires HB, omit shooting options such as --method be"),
        (ShootingPwl, _) => ("PWL_NONPERIODIC", "prescribed forcing does not repeat at the requested period from the shooting start time"),
        (Pwl, "hb" | "pstb" | "pac" | "pss" | "pnoise" | "hbmatch") =>
            ("PWL_NONPERIODIC", "harmonic balance requires repeating PWL from time zero with an integral number of cycles per fundamental period"),
        (TableModel, _) => ("TABLE_MODEL_UNSUPPORTED", "Verilog-A table_model is unsupported"),
        (SharedNoise, _) => ("CORRELATED_NOISE", "noise requires an unconditional additive I(p,n) contribution"),
        (VoltageLoop, _) => ("VOLTAGE_INDUCTOR_LOOP", "ideal constraint conflict: ideal voltage source in parallel with an inductor"),
        (SingularFlux, _) => ("SINGULAR_INDUCTANCE", "parallel winding flux requires |k| < 1"),
        (Laplace | Nport | Pwl | TransmissionLine | DiscreteSwitch | SmoothSwitch | TransportDelay | Jfet | FoundryDiode | Mos1 | BuiltinBsim4 | Bjt | BjtExcessPhase, _) => return Ok(()),
    };
    Err(Refusal {
        code,
        element: e.name.into(),
        origin: e.origin.map(ToString::to_string),
        analysis: analysis.into(),
        hint,
    })
}

/// Analysis-independent failures reported while binding a device, before
/// the caller attaches the SPICE source location or Verilog-A span.
pub fn binding_error(kind: Kind, name: &str) -> Refusal {
    support(
        Element {
            kind,
            name,
            origin: None,
        },
        "all",
    )
    .unwrap_err()
}
