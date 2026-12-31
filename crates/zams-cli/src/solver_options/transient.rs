//! Transient option resolution. Keep user input distinct from defaults until
//! each point's .options are available, before constructing its Newton system.
use crate::{number, Exit, Result};
use std::collections::BTreeMap;
use zams_solve::{
    Config, ErrPreset, OrderingPolicy, ReducedMode, SparseLuMode, SpiceDeck, TralConfig,
};

type Flags = BTreeMap<String, String>;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum ResolutionMode {
    LegacyV076,
    CanonicalRev31,
}
use ResolutionMode::*;
pub(crate) const MODE: ResolutionMode = LegacyV076;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Surface {
    Sim,
    Check,
    Cert,
    Study,
    Cosim,
    BatchPlan,
    McTran,
    MismatchTran,
    Sens,
}
use Surface::*;

impl Surface {
    // A positional deck with a preset is dispatched through sim. Study sim
    // also forwards the full grammar. MC --method selects a sampling scheme.
    fn full(self) -> bool {
        matches!(self, Sim | Study | BatchPlan)
    }

    // Only take options owned by this transient path. For example, MC's
    // sampling method must never be treated as an integration method.
    pub fn resolve(self, flags: &Flags) -> Result<SolverOptions> {
        let mut inputs = transient_flags(self)
            .filter_map(|key| flags.get(key).map(|v| (key.to_owned(), v.clone())))
            .collect();
        resolve_preset(MODE, self, &mut inputs)
    }

    pub fn measurement_config(
        self,
        deck: &crate::deck::LoadedDeck,
        circuit: &zams_solve::Circuit,
        flags: &Flags,
        stop: f64,
    ) -> Result<(Config, Vec<crate::four::Reading>)> {
        let mut config = deck.noise_config(circuit, flags, stop)?;
        self.resolve(flags)?.configure_analysis(&mut config);
        let four = crate::sim::configure_measurements(deck, circuit, stop, &mut config)?;
        Ok((config, four))
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Preset,
    Scalar(&'static str),
    Expert,
    Legacy,
}
struct OptionSpec {
    flag: &'static str,
    kind: Kind,
    surfaces: &'static [Surface],
}

const fn option(flag: &'static str, kind: Kind, surfaces: &'static [Surface]) -> OptionSpec {
    OptionSpec {
        flag,
        kind,
        surfaces,
    }
}

const SIM: &[Surface] = &[Sim, Study];
const OPTIONS: &[OptionSpec] = &[
    option(
        "--preset",
        Kind::Preset,
        &[Sim, Study, BatchPlan, Check, Cert, Sens],
    ),
    option("--method", Kind::Scalar("method"), SIM),
    option("--reltol", Kind::Scalar("reltol"), SIM),
    option(
        "--errpreset",
        Kind::Scalar("errpreset"),
        &[Sim, Study, Cosim],
    ),
    option("--sparse-lu-mode", Kind::Expert, SIM),
    option("--ordering-policy", Kind::Expert, SIM),
    option("--tral", Kind::Expert, SIM),
    option("--reduced-newton", Kind::Expert, SIM),
    option("--accuracy", Kind::Legacy, &[Sim, Study, BatchPlan]),
    option("--rc-fmax", Kind::Legacy, SIM),
    option("--condense", Kind::Legacy, SIM),
    option("--step-ladder", Kind::Legacy, SIM),
    option("--chord-depth", Kind::Legacy, SIM),
    option("--tral-certify", Kind::Legacy, SIM),
];

impl OptionSpec {
    fn accepts(&self, mode: ResolutionMode, surface: Surface) -> bool {
        match mode {
            LegacyV076 => self.surfaces.contains(&surface),
            CanonicalRev31 => match self.kind {
                Kind::Preset => true,
                Kind::Expert => surface.full(),
                Kind::Scalar(_) => surface.full() || self.surfaces.contains(&surface),
                Kind::Legacy => false,
            },
        }
    }
}

// Legacy positional decks use the batch planner for --accuracy. A
// canonical solver override implies a transient even without --preset.
pub(crate) fn positional_sim_option(mode: ResolutionMode, arg: &str) -> bool {
    OPTIONS.iter().any(|option| {
        option.flag == arg && option.kind != Kind::Legacy && option.accepts(mode, BatchPlan)
    })
}

pub(crate) fn transient_flags(surface: Surface) -> impl Iterator<Item = &'static str> {
    OPTIONS
        .iter()
        .filter(move |o| o.accepts(MODE, surface))
        .map(|o| o.flag)
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Preset {
    Cx,
    Ax,
    Mx,
    Vx,
}

fn expanded_reltol(preset: ErrPreset) -> f64 {
    match preset {
        ErrPreset::Conservative => 1e-5,
        ErrPreset::Moderate => 1e-4,
        ErrPreset::Liberal => 2.5e-4,
    }
}

impl Preset {
    pub(crate) fn parse(
        mode: ResolutionMode,
        surface: Surface,
        value: Option<&str>,
    ) -> Result<Self> {
        let legacy_mx = mode == LegacyV076 && matches!(surface, Check | Cert);
        match value {
            None | Some("cx") => Ok(Self::Cx),
            Some("ax") => Ok(Self::Ax),
            Some("mx") if surface.full() || legacy_mx => Ok(Self::Mx),
            Some("vx") if surface.full() => Ok(Self::Vx),
            _ if surface.full() => Err(Exit::Usage.error("--preset requires cx, ax, mx or vx")),
            _ if legacy_mx => Err(Exit::Usage.error("--preset requires cx, ax or mx")),
            _ => Err(Exit::Usage.error("--preset requires cx or ax")),
        }
    }

    pub(crate) fn mx_defaults(self) -> bool {
        matches!(self, Self::Mx | Self::Vx)
    }

    pub(crate) fn v_bypass(self) -> f64 {
        match self {
            Self::Cx => 0.,
            Self::Ax => 1e-6,
            Self::Mx | Self::Vx => 1e-4,
        }
    }

    #[cfg(test)]
    pub(crate) fn configure_deck(self, deck: &mut SpiceDeck, flags: &Flags) -> Result<()> {
        self.apply_scalars(LegacyV076, deck, flags, None)
    }

    fn apply_scalars(
        self,
        mode: ResolutionMode,
        deck: &mut SpiceDeck,
        flags: &Flags,
        explicit_error: Option<ErrPreset>,
    ) -> Result<()> {
        if self.v_bypass() != 0. {
            let value = format!("{:e}", self.v_bypass());
            if mode == LegacyV076 {
                deck.options.insert("v_bypass".into(), value);
            } else {
                deck.options.entry("v_bypass".into()).or_insert(value);
            }
        }
        // Only a real CLI scalar replaces the corresponding deck entry.
        for option in OPTIONS {
            if let Kind::Scalar(key) = option.kind {
                if let Some(value) = flags.get(option.flag) {
                    deck.options.insert(key.into(), value.clone());
                }
            }
        }
        if mode == CanonicalRev31 {
            if self.mx_defaults() {
                deck.options
                    .entry("errpreset".into())
                    .or_insert_with(|| "liberal".into());
            }
            // Missing method, vntol, abstol, trtol and chgtol retain the
            // SPICE reader's base defaults. In particular method defaults to Trap.
            let reltol = explicit_error
                .map(expanded_reltol)
                .unwrap_or(if self.mx_defaults() { 2.5e-4 } else { 1e-4 });
            deck.options
                .entry("reltol".into())
                .or_insert_with(|| format!("{reltol:e}"));
        } else if self.mx_defaults() && !flags.contains_key("--reltol") {
            let rtol = deck.transient_config()?.rtol;
            if !rtol.is_finite() || rtol <= 0. {
                return Err("invalid Newton tolerance".into());
            }
            deck.options
                .insert("reltol".into(), format!("{:e}", rtol.max(2.5e-4)));
        }
        Ok(())
    }
    pub(crate) fn configure_steps(
        self,
        config: &mut zams_solve::Config,
        tmax: Option<f64>,
        env: &zams_api::env::ZamsEnv,
    ) -> Option<zams_solve::ReducedPreset> {
        use zams_solve::ReducedPreset;
        config.reduced_step_control =
            self != Self::Cx && config.mx_step_policy.unwrap_or(config.reduced_newton);
        if !config.reduced_step_control {
            return None;
        }
        if self == Self::Ax {
            return Some(ReducedPreset::Ax);
        }
        if !config.adaptive || config.noise_fmax.is_some() || config.white_noise_seed.is_some() {
            return None;
        }
        // Apply before measurement, Fourier and source sampling limits.
        // VX shares MX's TSTEP fallback, but an explicit TMAX bounds
        // both the adaptive proposal and the edge-resolution reference.
        let ceiling = match (self, tmax) {
            (Self::Vx, Some(limit)) => limit,
            _ => f64::INFINITY,
        };
        let reference_max_step = (config.max_step * 4.).min(ceiling);
        config.max_step = (config.max_step * env.max_step).min(ceiling);
        Some(ReducedPreset::Mx { reference_max_step })
    }
}

pub(crate) fn reduced_mode(flags: &Flags) -> Result<ReducedMode> {
    match flags.get("--reduced-newton").map(String::as_str) {
        None | Some("off") => Ok(ReducedMode::Off),
        Some("" | "on") => Ok(ReducedMode::On),
        Some("auto") => Ok(ReducedMode::Auto),
        Some(value) => {
            Err(format!("--reduced-newton requires on, off or auto, got {value:?}").into())
        }
    }
}

// Before a circuit is available, auto counts as off.
pub(crate) fn newton_and_step_ladder(flags: &Flags) -> Result<(bool, bool)> {
    let reduced_newton = reduced_mode(flags)? == ReducedMode::On;
    let step_ladder = match flags.get("--step-ladder").map(String::as_str) {
        None => reduced_newton,
        Some("" | "on" | "sqrt2") => true,
        Some("off") => false,
        Some(value) => {
            return Err(format!("--step-ladder requires on or off, or sqrt2, got {value:?}").into())
        }
    };
    Ok((reduced_newton, step_ladder))
}

/// Options needed before deck elaboration. The controller can be completed
/// after sim has validated its other options (error bars can force TRAL off).
#[derive(Clone, Copy)]
pub(crate) struct SolverOptions {
    mode: ResolutionMode,
    pub preset: Preset,
    explicit_error: Option<ErrPreset>,
    pub prune_stubs: bool,
    pub fold: bool,
    pub rc_fmax: Option<f64>,
    pub optimize: bool,
    pub customized: bool,
    pub sparse_lu_mode: SparseLuMode,
    pub ordering_policy: OrderingPolicy,
    pub tral_defaults: TralConfig,
    pub default_tral: bool,
    pub reduced_mode: ReducedMode,
    pub requested_tral: Option<bool>,
    pub step_ladder: bool,
    pub chord_depth: Option<u8>,
    pub certify: Option<bool>,
    pub condense: Option<bool>,
}

pub(crate) fn resolve_preset(
    mode: ResolutionMode,
    surface: Surface,
    flags: &mut Flags,
) -> Result<SolverOptions> {
    let mut customized = false;
    for spec in OPTIONS {
        if let Some(value) = flags.get(spec.flag) {
            if !spec.accepts(mode, surface) {
                return Err(Exit::Usage.error(format!("unsupported option {}", spec.flag)));
            }
            if spec.kind == Kind::Expert {
                customized = true;
                if mode == CanonicalRev31
                    && matches!(spec.flag, "--tral" | "--reduced-newton")
                    && !matches!(value.as_str(), "off" | "on")
                {
                    return Err(Exit::Usage.error(format!("{} requires off or on", spec.flag)));
                }
            }
        }
    }
    let explicit = flags.remove("--preset");
    let preset = Preset::parse(mode, surface, explicit.as_deref())?;
    if preset == Preset::Vx {
        for key in [
            "--restart",
            "--save-state",
            "--checkpoint-on-failure",
            "--incremental",
            "--noise-fmax",
            "--noise-fmin",
            "--noise-seed",
            "--noise-flicker",
            "--noise-scale",
        ] {
            if flags.contains_key(key) {
                return Err(format!("--preset vx is incompatible with {key}").into());
            }
        }
        if crate::on_off(flags, "--tral")? == Some(true)
            || crate::on_off(flags, "--tral-certify")? == Some(true)
        {
            return Err(Exit::Usage.error("--preset vx requires --tral off"));
        }
        if mode == LegacyV076
            && flags.contains_key("--reduced-newton")
            && reduced_mode(flags)? != ReducedMode::On
        {
            return Err("--preset vx requires --reduced-newton on".into());
        }
    }

    // Legacy sim defers bad scalar diagnostics to the deck reader.
    let explicit_error = if mode == CanonicalRev31 || surface == Cosim {
        flags.get("--errpreset").map(|v| v.parse()).transpose()?
    } else {
        None
    };
    let mx = preset.mx_defaults();
    let fold = preset != Preset::Cx;
    let prune_stubs = fold || (mode == LegacyV076 && surface.full() && explicit.is_some());
    let mut tral_defaults = TralConfig::default();
    if mx {
        tral_defaults.rho_v = 2.5e-4;
        tral_defaults.certify = true;
    }
    // Preserve the v0.76 expansion order and the actual flags consumed
    // by downstream deck readers. Canonical defaults never become CLI input.
    if mode == LegacyV076 && fold {
        if mx {
            flags
                .entry("--method".into())
                .or_insert_with(|| "trap".into());
            flags
                .entry("--errpreset".into())
                .or_insert_with(|| "liberal".into());
        } else {
            flags
                .entry("--chord-depth".into())
                .or_insert_with(|| "3".into());
            flags.entry("--tral".into()).or_insert_with(|| "off".into());
        }
        flags
            .entry("--reduced-newton".into())
            .or_insert_with(|| "on".into());
    }
    let fmax = flags
        .get("--rc-fmax")
        .map(|s| number("--rc-fmax", s))
        .transpose()?
        .or(mx.then_some(1e10));
    if fmax.is_some_and(|f| f * 0.001 <= 0. || !(std::f64::consts::TAU * f).is_finite()) {
        return Err("--rc-fmax requires a positive finite band edge".into());
    }
    let sparse_lu_mode = match flags.remove("--sparse-lu-mode").as_deref() {
        None | Some("cross-stage") => SparseLuMode::CrossStageRefactor,
        Some("full") => SparseLuMode::FullFactorPerStage,
        Some("stale-lu-gmres") => SparseLuMode::StaleLuGmres,
        Some(value) => {
            return Err(crate::Exit::Usage.error(format!(
                "--sparse-lu-mode requires cross-stage, full or stale-lu-gmres, got {value:?}"
            )))
        }
    };
    let ordering_policy = match flags.remove("--ordering-policy").as_deref() {
        None | Some("amd") => OrderingPolicy::AmdDefault,
        Some("auto-pex") => OrderingPolicy::AutoPex,
        Some("nd") => OrderingPolicy::NestedDissection,
        Some(value) => {
            return Err(crate::Exit::Usage.error(format!(
                "--ordering-policy requires amd, auto-pex or nd, got {value:?}"
            )))
        }
    };

    let default_tral = match preset {
        Preset::Cx => {
            mode == LegacyV076
                && (surface == Check
                    || (explicit.is_none() && matches!(surface, Sim | Study | BatchPlan | McTran)))
        }
        Preset::Mx => surface != Check,
        Preset::Ax | Preset::Vx => false,
    };
    let mut options = SolverOptions {
        mode,
        preset,
        explicit_error,
        prune_stubs,
        fold,
        rc_fmax: fmax,
        optimize: prune_stubs || fmax.is_some(),
        customized,
        sparse_lu_mode,
        ordering_policy,
        tral_defaults,
        default_tral,
        reduced_mode: if fold {
            ReducedMode::On
        } else {
            ReducedMode::Off
        },
        requested_tral: None,
        step_ladder: fold,
        chord_depth: (preset == Preset::Ax).then_some(3),
        certify: None,
        condense: None,
    };
    if mode == CanonicalRev31 && options.customized {
        options.requested_tral = crate::on_off(flags, "--tral")?;
        if flags.contains_key("--reduced-newton") {
            options.reduced_mode = reduced_mode(flags)?;
        }
    }
    Ok(options)
}

impl SolverOptions {
    pub fn finish_sim(&mut self, flags: &Flags) -> Result<()> {
        if self.mode == CanonicalRev31 {
            // Error bars may have disabled TRAL since the preflight.
            self.requested_tral = crate::on_off(flags, "--tral")?;
            return Ok(());
        }
        let condense = crate::on_off(flags, "--condense")?;
        let reduced_mode = reduced_mode(flags)?;
        let (_, step_ladder) = newton_and_step_ladder(flags)?;
        let chord_depth = flags
            .get("--chord-depth")
            .map(|s| {
                crate::integer::<u8>(s)
                    .ok()
                    .filter(|n| (1..=4).contains(n))
                    .ok_or_else(|| {
                        format!("--chord-depth requires an integer from 1 through 4, got {s:?}")
                    })
            })
            .transpose()?;
        let requested_tral = crate::on_off(flags, "--tral")?;
        let certify = crate::on_off(flags, "--tral-certify")?;
        if certify == Some(true) && requested_tral == Some(false) {
            return Err("--tral-certify requires --tral on".into());
        }

        self.condense = condense;
        self.reduced_mode = reduced_mode;
        self.step_ladder = step_ladder;
        self.chord_depth = chord_depth;
        self.requested_tral = requested_tral;
        self.certify = certify;
        Ok(())
    }

    pub fn configure_deck(&self, deck: &mut SpiceDeck, flags: &Flags) -> Result<()> {
        self.preset
            .apply_scalars(self.mode, deck, flags, self.explicit_error)
    }

    // Analyses without sim's topology and native adapter passes start from
    // a deck config. Preserve their own measurement and mesh constraints.
    pub fn configure_analysis(&self, config: &mut Config) {
        config.reduced_newton = self.reduced_mode == ReducedMode::On;
        config.reduced_step_control = self.preset != Preset::Cx;
        if self.mode == CanonicalRev31 {
            config.step_ladder = self.step_ladder;
            config.chord_depth = self.chord_depth.unwrap_or(config.chord_depth);
        }
        config.tral = self
            .requested_tral
            .unwrap_or(self.default_tral)
            .then_some(self.tral_defaults);
        self.configure_policy(config);
    }

    pub fn configure_cosim(&self, deck: &SpiceDeck, config: &mut Config) {
        self.configure_analysis(config);
        if let Some(error) = self.explicit_error {
            config.errpreset = error;
            if self.mode == CanonicalRev31 && !deck.options.contains_key("reltol") {
                config.rtol = expanded_reltol(error);
            }
        }
    }

    pub fn configure_policy(&self, config: &mut Config) {
        // Legacy latency and reference step control also consult the live circuit.
        config.mx_step_policy = match self.mode {
            LegacyV076 => None,
            CanonicalRev31 => Some(self.preset != Preset::Cx),
        };
        config.preserve_chgtol = self.mode == CanonicalRev31;
        config.sparse_lu_mode = self.sparse_lu_mode;
        config.ordering_policy = self.ordering_policy;
    }
}

#[cfg(test)]
pub(crate) fn apply_preset(flags: &mut Flags) -> Result<(Preset, Option<f64>, TralConfig)> {
    let options = resolve_preset(LegacyV076, Sim, flags)?;
    Ok((options.preset, options.rc_fmax, options.tral_defaults))
}

#[test]
fn legacy_step_policy_defers_to_the_solver() -> Result<()> {
    for preset in ["cx", "ax", "mx", "vx"] {
        let mut flags = Flags::from([("--preset".into(), preset.into())]);
        let solver = resolve_preset(LegacyV076, Sim, &mut flags)?;
        let mut config = Config {
            mx_step_policy: Some(true),
            ..Default::default()
        };
        solver.configure_analysis(&mut config);
        assert_eq!(config.mx_step_policy, None, "{preset}");
    }
    Ok(())
}

#[cfg(test)]
mod contract_matrix {
    use super::*;
    use crate::{
        env_compat::{self, PREFIX},
        outcome::classify,
    };
    use zams_solve::{parse_spice_str, CircuitBuilder, Method, Simulator, GROUND};

    const PRESETS: [&str; 4] = ["cx", "ax", "mx", "vx"];

    fn inputs(args: &str) -> Flags {
        let mut flags = Flags::new();
        let mut words = args.split_whitespace();
        while let Some(flag) = words.next() {
            assert!(flags
                .insert(flag.into(), words.next().unwrap().into())
                .is_none());
        }
        flags
    }

    fn point(args: &str, options: &str) -> Result<(SolverOptions, Config)> {
        let mut flags = inputs(args);
        let mut solver = resolve_preset(CanonicalRev31, Sim, &mut flags)?;
        solver.finish_sim(&flags)?;
        let mut deck = parse_spice_str(
            &format!("matrix\nR1 a 0 1k\n{options}\n.tran 1n 20n\n.end\n"),
            None,
        )?;
        solver.configure_deck(&mut deck, &flags)?;
        crate::sim::configure_accuracy(&mut deck, false, solver.preset.mx_defaults(), solver.mode)?;
        let mut config = deck.transient_config()?;
        solver.configure_analysis(&mut config);
        Ok((solver, config))
    }

    #[test]
    fn presets_by_error_budget_20() -> Result<()> {
        let mut cells = 0;
        for preset in ["", "cx", "ax", "mx", "vx"] {
            let mx = matches!(preset, "mx" | "vx");
            let reference = matches!(preset, "" | "cx");
            for (error, expected, reltol) in [
                (
                    "",
                    if mx {
                        ErrPreset::Liberal
                    } else {
                        ErrPreset::Moderate
                    },
                    if mx { 2.5e-4 } else { 1e-4 },
                ),
                ("--errpreset conservative", ErrPreset::Conservative, 1e-5),
                ("--errpreset moderate", ErrPreset::Moderate, 1e-4),
                ("--errpreset liberal", ErrPreset::Liberal, 2.5e-4),
            ] {
                let args = if preset.is_empty() {
                    error.to_owned()
                } else {
                    format!("--preset {preset} {error}")
                };
                let (s, c) = point(&args, "")?;
                assert_eq!(s.preset == Preset::Cx, reference, "{args}");
                assert_eq!(
                    (s.prune_stubs, s.fold, s.optimize),
                    (!reference, !reference, !reference),
                    "{args}"
                );
                assert_eq!(s.rc_fmax, mx.then_some(1e10), "{args}");
                assert_eq!(c.tral.is_some(), preset == "mx", "{args}");
                assert_eq!(c.reduced_newton, !reference, "{args}");
                assert_eq!(
                    (c.errpreset, c.rtol, c.method),
                    (expected, reltol, Method::SpiceTrap),
                    "{args}"
                );
                assert!(!s.customized);
                cells += 1;
            }
        }
        assert_eq!(cells, 20);
        Ok(())
    }

    #[test]
    fn expert_overrides_32() -> Result<()> {
        let mut cells = 0;
        let experts = OPTIONS
            .iter()
            .filter(|s| s.kind == Kind::Expert)
            .map(|s| s.flag)
            .collect::<Vec<_>>();
        assert_eq!(
            experts,
            [
                "--sparse-lu-mode",
                "--ordering-policy",
                "--tral",
                "--reduced-newton"
            ]
        );
        for preset in PRESETS {
            for (flag, values) in [
                ("--sparse-lu-mode", ["full", "invalid"]),
                ("--ordering-policy", ["nd", "invalid"]),
                ("--tral", ["off", "on"]),
                ("--reduced-newton", ["off", "on"]),
            ] {
                for value in values {
                    let args = format!("--preset {preset} {flag} {value}");
                    let result = point(&args, "");
                    if value == "invalid" || (preset == "vx" && flag == "--tral" && value == "on") {
                        let error = result.err().expect("invalid expert setting accepted");
                        assert_eq!(classify(error.as_ref()) as u8, 2, "{args}");
                        assert!(error.to_string().contains(flag), "{args}");
                    } else {
                        let (s, mut c) = result?;
                        assert!(s.customized, "{args}");
                        assert_eq!(c.mx_step_policy, Some(preset != "cx"), "{args}");
                        let policy = s.preset.configure_steps(&mut c, None, &Default::default());
                        assert_eq!(policy.is_some(), preset != "cx", "{args}");
                        assert_eq!(
                            c.max_step,
                            if matches!(preset, "mx" | "vx") {
                                6. * 1e-9
                            } else {
                                1e-9
                            }
                        );
                        match flag {
                            "--sparse-lu-mode" => {
                                assert_eq!(c.sparse_lu_mode, SparseLuMode::FullFactorPerStage)
                            }
                            "--ordering-policy" => {
                                assert_eq!(c.ordering_policy, OrderingPolicy::NestedDissection)
                            }
                            "--tral" => assert_eq!(c.tral.is_some(), value == "on"),
                            "--reduced-newton" => assert_eq!(c.reduced_newton, value == "on"),
                            _ => unreachable!(),
                        }
                    }
                    cells += 1;
                }
            }
        }
        assert_eq!(cells, 32);
        Ok(())
    }

    #[test]
    fn scalar_precedence_and_charge_floor_16() -> Result<()> {
        let mut cells = 0;
        for (cli, deck, rtol) in [
            (
                "--reltol 9e-6 --errpreset liberal",
                ".options reltol=3e-6",
                9e-6,
            ),
            ("--reltol 8e-6 --errpreset conservative", "", 8e-6),
            ("--preset mx --reltol 7e-6", "", 7e-6),
            (
                "--preset vx --errpreset moderate",
                ".options reltol=1e-6",
                1e-6,
            ),
            ("--preset mx", ".options reltol=2e-6", 2e-6),
            ("--preset ax", ".options reltol=3e-6", 3e-6),
            ("--preset mx --errpreset conservative", "", 1e-5),
            ("--preset ax --errpreset liberal", "", 2.5e-4),
            ("--preset vx", "", 2.5e-4),
            ("", "", 1e-4),
        ] {
            let (s, c) = point(cli, deck)?;
            assert_eq!(c.rtol, rtol, "{cli} {deck}");
            assert!(!s.customized);
            cells += 1;
        }
        for (cli, method, error) in [
            ("--preset mx", Method::Gear2, ErrPreset::Conservative),
            (
                "--method be --errpreset moderate",
                Method::BackwardEuler,
                ErrPreset::Moderate,
            ),
        ] {
            let (_, c) = point(
                cli,
                ".options method=gear errpreset=conservative vntol=9e-8 trtol=3",
            )?;
            assert_eq!(
                (c.method, c.errpreset, c.atol, c.trtol),
                (method, error, 9e-8, Some(3.))
            );
            cells += 1;
        }
        for preset in PRESETS {
            let (solver, mut config) = point(
                &format!("--preset {preset} --errpreset liberal"),
                ".options chgtol=5e-17",
            )?;
            assert_eq!(config.chgtol, Some(5e-17), "{preset} deck");
            let mut builder = CircuitBuilder::new();
            let a = builder.node("a");
            builder.resistor(a, GROUND, 1000.);
            let mut circuit = builder.build()?;
            circuit.set_reduced_preset(solver.preset.configure_steps(
                &mut config,
                None,
                &Default::default(),
            ));
            let sim = Simulator::new(circuit, config, vec![], true)?;
            assert_eq!(sim.config.chgtol, Some(5e-17), "{preset} solver");
            cells += 1;
        }
        assert_eq!(cells, 16);
        Ok(())
    }

    #[test]
    fn command_surfaces_and_environment_16() -> Result<()> {
        let mut cells = 0;
        for (surface, full) in [
            (Sim, true),
            (Check, false),
            (Cert, false),
            (Study, true),
            (Cosim, false),
            (BatchPlan, true),
            (McTran, false),
            (MismatchTran, false),
            (Sens, false),
        ] {
            if surface == BatchPlan {
                for key in ["--preset", "--reltol", "--tral", "--reduced-newton"] {
                    assert!(positional_sim_option(CanonicalRev31, key));
                    assert_eq!(positional_sim_option(LegacyV076, key), key == "--preset");
                }
                assert!(!positional_sim_option(LegacyV076, "--accuracy"));
            }
            let cx = resolve_preset(CanonicalRev31, surface, &mut Flags::new())?;
            assert_eq!(cx.preset, Preset::Cx);
            assert!(!cx.optimize && !cx.default_tral);
            let ax = resolve_preset(CanonicalRev31, surface, &mut inputs("--preset ax"))?;
            assert_eq!(ax.preset, Preset::Ax);
            for args in ["--preset mx", "--preset vx", "--tral off"] {
                let result = resolve_preset(CanonicalRev31, surface, &mut inputs(args));
                assert_eq!(result.is_ok(), full, "{surface:?} {args}");
                if let Err(e) = result {
                    assert_eq!(classify(e.as_ref()), Exit::Usage);
                }
            }
            cells += 1;
        }
        let allowed = env_compat::STARTUP_ALLOWLIST;
        assert_eq!(
            allowed
                .iter()
                .collect::<std::collections::BTreeSet<_>>()
                .len(),
            36
        );
        assert!(allowed.iter().all(|key| !key.contains('*')));
        for (names, valid) in [
            (
                &[
                    "CACHE_DIR",
                    "DIGITAL_BIN",
                    "OPENVAF_BIN",
                    "OSDI_DIR",
                    "SKY130_MODELS",
                ][..],
                true,
            ),
            (
                &[
                    "BIN",
                    "BUILD_SHA",
                    "REQUIRE_PDK_BUNDLES",
                    "TEST_CLI",
                    "VPI_SOCK",
                    "ZIP",
                ][..],
                true,
            ),
            (&["LIB"][..], true),
            (&["OSDI_BATCH"][..], false),
            (&["TEST_ISOLATED"][..], false),
            (&["REQUIRE_UNLISTED"][..], false),
            (&["OSDI_DIR", "OSDI_DIR_EXTRA"][..], false),
        ] {
            let keys = std::iter::once("PATH".into())
                .chain(names.iter().map(|name| format!("{PREFIX}{name}").into()));
            let result = env_compat::validate_startup(keys);
            assert_eq!(result.is_ok(), valid, "{names:?}");
            if let Err(e) = result {
                assert_eq!(classify(e.as_ref()), Exit::Usage);
            }
            cells += 1;
        }
        assert_eq!(cells, 16);
        Ok(())
    }
}
