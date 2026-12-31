//! Transient option resolution. Keep user input distinct from defaults until
//! each point's .options are available, before constructing its Newton system.
use crate::{Exit, Result};
use std::collections::BTreeMap;
use zams_solve::{
    Config, ErrPreset, OrderingPolicy, ReducedMode, SparseLuMode, SpiceDeck, TralConfig,
};

type Flags = BTreeMap<String, String>;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum ResolutionMode {
    CanonicalRev31,
}
use ResolutionMode::*;
pub(crate) const MODE: ResolutionMode = ResolutionMode::CanonicalRev31;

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
    option("--vntol", Kind::Scalar("vntol"), SIM),
    option("--abstol", Kind::Scalar("abstol"), SIM),
    option("--chgtol", Kind::Scalar("chgtol"), SIM),
    option("--trtol", Kind::Scalar("trtol"), SIM),
    option(
        "--errpreset",
        Kind::Scalar("errpreset"),
        &[Sim, Study, Cosim],
    ),
    option("--sparse-lu-mode", Kind::Expert, SIM),
    option("--ordering-policy", Kind::Expert, SIM),
    option("--tral", Kind::Expert, SIM),
    option("--reduced-newton", Kind::Expert, SIM),
];

impl OptionSpec {
    fn accepts(&self, mode: ResolutionMode, surface: Surface) -> bool {
        match mode {
            CanonicalRev31 => match self.kind {
                Kind::Preset => true,
                Kind::Expert => surface.full(),
                Kind::Scalar(_) => surface.full() || self.surfaces.contains(&surface),
            },
        }
    }
}

pub(crate) fn positional_sim_option(mode: ResolutionMode, arg: &str) -> bool {
    OPTIONS
        .iter()
        .any(|option| option.flag == arg && option.accepts(mode, BatchPlan))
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
        let CanonicalRev31 = mode;
        match value {
            None | Some("cx") => Ok(Self::Cx),
            Some("ax") => Ok(Self::Ax),
            Some("mx") if surface.full() => Ok(Self::Mx),
            Some("vx") if surface.full() => Ok(Self::Vx),
            _ if surface.full() => Err(Exit::Usage.error("--preset requires cx, ax, mx or vx")),
            _ => Err(Exit::Usage.error("--preset requires cx or ax")),
        }
    }

    pub(crate) fn report_policy(self, customized: bool) -> zams_api::result_v3::ResolvedPolicy {
        zams_api::result_v3::ResolvedPolicy {
            preset: format!("{self:?}").to_lowercase(),
            customized,
            solvpol2_sha256: None,
            topology_digest: None,
            artifact_digest: None,
            pruned_floating_stubs: 0,
            permanent_shunt_siemens: 0.,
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
        self.apply_scalars(
            deck,
            flags,
            flags.get("--errpreset").map(|v| v.parse()).transpose()?,
        )
    }

    fn apply_scalars(
        self,
        deck: &mut SpiceDeck,
        flags: &Flags,
        explicit_error: Option<ErrPreset>,
    ) -> Result<()> {
        if self.v_bypass() != 0. {
            let value = format!("{:e}", self.v_bypass());
            deck.options.entry("v_bypass".into()).or_insert(value);
        }
        // Only a real CLI scalar replaces the corresponding deck entry.
        for option in OPTIONS {
            if let Kind::Scalar(key) = option.kind {
                if let Some(value) = flags.get(option.flag) {
                    deck.options.insert(key.into(), value.clone());
                }
            }
        }
        for key in ["reltol", "abstol", "vntol", "trtol", "chgtol"] {
            if let Some(value) = deck.options.get(key) {
                if crate::number(key, value)? <= 0. {
                    return Err(format!("{key} must be finite and positive").into());
                }
            }
        }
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

fn reduced_mode(flags: &Flags) -> Result<ReducedMode> {
    match flags.get("--reduced-newton").map(String::as_str) {
        None | Some("off") => Ok(ReducedMode::Off),
        Some("on") => Ok(ReducedMode::On),
        _ => Err(Exit::Usage.error("--reduced-newton requires off or on")),
    }
}

/// Options needed before deck elaboration. The controller can be completed
/// after sim has validated its other options (error bars can force TRAL off).
#[derive(Clone, Copy)]
pub(crate) struct SolverOptions {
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
}

/// Validate restricted transient settings before any model or digital backend
/// is opened. Sampling options such as MC --method belong to their own parser.
pub(crate) fn validate_surface(args: &[String]) -> Result<()> {
    let mut words = args
        .iter()
        .map(String::as_str)
        .filter(|s| !matches!(*s, "--json" | "--ngspice-compat"));
    if args.iter().any(|arg| crate::help::is_help(arg)) {
        return Ok(());
    }
    let surface = match (words.next(), words.next()) {
        (Some("study"), Some("sim")) => Study,
        (Some("why"), _) => Sim,
        (Some("cert"), _) => Cert,
        (Some("check"), _) => Check,
        (Some("cosim"), _) => Cosim,
        (Some("mc"), _) if args.windows(2).any(|p| p == ["--analysis", "tran"]) => McTran,
        (Some("mismatch"), Some("tran")) => MismatchTran,
        (Some("sens"), _) => Sens,
        _ => return Ok(()),
    };
    let mut inputs = Flags::new();
    for pair in args.windows(2) {
        if OPTIONS
            .iter()
            .any(|o| o.flag == pair[0] && matches!(o.kind, Kind::Preset | Kind::Expert))
        {
            inputs.insert(pair[0].clone(), pair[1].clone());
        }
    }
    let solver = resolve_preset(MODE, surface, &mut inputs)?;
    if crate::outcome::json() {
        // A grouped analysis can have many circuits. Describe its common
        // settings without attaching a single point's digest to the group.
        crate::outcome::report().policy = Some(solver.preset.report_policy(solver.customized));
    }
    Ok(())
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
            if let Kind::Scalar("reltol" | "abstol" | "vntol" | "trtol" | "chgtol") = spec.kind {
                if !matches!(crate::number(spec.flag,value),Ok(x) if x>0.) {
                    return Err(
                        Exit::Usage.error(format!("{} must be finite and positive", spec.flag))
                    );
                }
            }
            if spec.kind == Kind::Expert {
                customized = true;
                if matches!(spec.flag, "--tral" | "--reduced-newton")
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
        if crate::on_off(flags, "--tral")? == Some(true) {
            return Err(Exit::Usage.error("--preset vx requires --tral off"));
        }
    }

    let explicit_error = flags
        .get("--errpreset")
        .map(|v| v.parse())
        .transpose()
        .map_err(|_| Exit::Usage.error("--errpreset requires conservative, moderate or liberal"))?;
    let mx = preset.mx_defaults();
    let fold = preset != Preset::Cx;
    let prune_stubs = fold;
    let mut tral_defaults = TralConfig {
        certify: true,
        ..Default::default()
    };
    if mx {
        tral_defaults.rho_v = 2.5e-4;
    }
    let fmax = mx.then_some(1e10);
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

    let default_tral = preset == Preset::Mx;
    let mut options = SolverOptions {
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
    };
    if options.customized {
        options.requested_tral = crate::on_off(flags, "--tral")?;
        if flags.contains_key("--reduced-newton") {
            options.reduced_mode = reduced_mode(flags)?;
        }
    }
    Ok(options)
}

impl SolverOptions {
    pub fn finish_sim(&mut self, flags: &Flags) -> Result<()> {
        // Error bars may have disabled TRAL since the preflight.
        self.requested_tral = crate::on_off(flags, "--tral")?;
        Ok(())
    }

    pub fn configure_deck(&self, deck: &mut SpiceDeck, flags: &Flags) -> Result<()> {
        self.preset.apply_scalars(deck, flags, self.explicit_error)
    }

    // Analyses without sim's topology and native adapter passes start from
    // a deck config. Preserve their own measurement and mesh constraints.
    pub fn configure_analysis(&self, config: &mut Config) {
        config.reduced_newton = self.reduced_mode == ReducedMode::On;
        config.reduced_step_control = self.preset != Preset::Cx;
        config.step_ladder = self.step_ladder;
        config.chord_depth = self.chord_depth.unwrap_or(config.chord_depth);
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
            if !deck.options.contains_key("reltol") {
                config.rtol = expanded_reltol(error);
            }
        }
    }

    pub fn configure_policy(&self, config: &mut Config) {
        use zams_api::solvpol2::Preset as WirePreset;
        config.policy_inputs.preset = match self.preset {
            Preset::Cx => WirePreset::Cx,
            Preset::Ax => WirePreset::Ax,
            Preset::Mx => WirePreset::Mx,
            Preset::Vx => WirePreset::Vx,
        };
        config.mx_step_policy = Some(self.preset != Preset::Cx);
        config.sparse_lu_mode = self.sparse_lu_mode;
        config.ordering_policy = self.ordering_policy;
    }
}

#[cfg(test)]
pub(crate) fn apply_preset(flags: &mut Flags) -> Result<(Preset, Option<f64>, TralConfig)> {
    let options = resolve_preset(MODE, Sim, flags)?;
    Ok((options.preset, options.rc_fmax, options.tral_defaults))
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
                }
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
